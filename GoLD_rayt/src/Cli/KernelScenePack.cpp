// The kernel renderer's scene from a scene file, and the --device cpu-kernel | gpu render (Cli/KernelScenePack.hpp, docs/GPU.md).
#include "pch.h"
#include "Cli/KernelScenePack.hpp"

#include "Accelerators/EmbreeMesh.hpp"   // detail::embreeDevice
#include "Geometry/ProceduralMesh.hpp"
#include "Geometry/TriangleMesh.hpp"
#include "Gpu/GpuDevice.hpp"
#include "IO/PlyLoader.hpp"
#include "Kernel/PathTracer.hpp"
#include "Render/Camera.hpp"
#include "Render/Film.hpp"
#include "Cli/RenderPipeline.hpp"
#include "Cli/Scene.hpp"
#include "Cli/SceneFile.hpp"
#include "Lights/EnvLight.hpp"
#include "Materials/Dielectric.hpp"
#include "Core/SpectralTexture.hpp"
#include "Core/Texture.hpp"
#include "Lights/PointLight.hpp"
#include "Materials/Lambertian.hpp"
#include "Materials/LayeredCoat.hpp"
#include "Materials/Medium.hpp"
#include "Materials/RoughConductor.hpp"

#include <embree4/rtcore.h>
#include <omp.h>

#include <chrono>
#include <cmath>
#include <glm/gtc/matrix_transform.hpp>

namespace rayt::cli {

namespace {

    kernel::KFloat3 F3(const Vector3& v) { return { float(v.x), float(v.y), float(v.z) }; }

    /// Appends a triangle mesh (world space) with one material; the face normals follow the engine's Triangle (Geometry/TriangleMesh.hpp).
    void AddMesh(const TriangleMesh& mesh, uint32_t material, KernelSceneHost& out) {
        const uint32_t base = uint32_t(out.positions.size());
        const bool smooth = mesh.hasNormals();
        const bool hasUv = mesh.uv.size() == mesh.p.size();   // else the engine's default uv (0, 0)
        for (size_t i = 0; i < mesh.p.size(); ++i) {
            out.positions.push_back(F3(mesh.p[i]));
            out.normals.push_back(smooth ? F3(mesh.n[i]) : kernel::KFloat3{ 0, 0, 0 });
            out.uvs.push_back(hasUv ? kernel::KFloat2{ float(mesh.uv[i].x), float(mesh.uv[i].y) } : kernel::KFloat2{ 0, 0 });
        }
        for (size_t t = 0; t < mesh.numTriangles(); ++t) {
            const int i0 = mesh.indices[3 * t], i1 = mesh.indices[3 * t + 1], i2 = mesh.indices[3 * t + 2];
            const Vector3 e1 = mesh.p[size_t(i1)] - mesh.p[size_t(i0)], e2 = mesh.p[size_t(i2)] - mesh.p[size_t(i0)];
            const Vector3 c = glm::cross(e1, e2);
            const Real area = Real(0.5) * glm::length(c);
            Vector3 ng = area > Real(0) ? c / (Real(2) * area) : Vector3(0, 1, 0);
            if (smooth && glm::dot(ng, mesh.n[size_t(i0)] + mesh.n[size_t(i1)] + mesh.n[size_t(i2)]) < Real(0)) ng = -ng;
            out.indices.insert(out.indices.end(), { base + uint32_t(i0), base + uint32_t(i1), base + uint32_t(i2) });
            out.faceNormals.push_back(F3(ng));
            out.triMaterial.push_back(material);
            out.triLight.push_back(-1);
            out.triSmooth.push_back(smooth ? 1 : 0);
        }
    }

    /// Appends a quad (two triangles that face cross(edge1, edge2), as the engine's Quad); light >= 0: the quad light they belong to.
    void AddQuad(const Point3& c, const Vector3& e1, const Vector3& e2, uint32_t material, int32_t light, KernelSceneHost& out) {
        const uint32_t base = uint32_t(out.positions.size());
        // the quad's uv: a along edge1, b along edge2 (Geometry/Quad.hpp), linear over each of the two triangles
        const kernel::KFloat2 uv[4] = { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 } };
        int k = 0;
        for (const Point3& p : { c, c + e1, c + e1 + e2, c + e2 }) {
            out.positions.push_back(F3(p));
            out.normals.push_back({ 0, 0, 0 });
            out.uvs.push_back(uv[k++]);
        }
        const kernel::KFloat3 n = F3(glm::normalize(glm::cross(e1, e2)));
        const uint32_t tris[2][3] = { { 0, 1, 2 }, { 0, 2, 3 } };
        for (const auto& t : tris) {
            out.indices.insert(out.indices.end(), { base + t[0], base + t[1], base + t[2] });
            out.faceNormals.push_back(n);
            out.triMaterial.push_back(material);
            out.triLight.push_back(light);
            out.triSmooth.push_back(0);
        }
    }

    /// A conductor's parameters in float (the engine's are double).
    void ToFloat(const kernel::ConductorParams<Real>& c, kernel::ConductorParams<float>& k) {
        for (int i = 0; i < 3; ++i) { k.eta[i] = float(c.eta[i]); k.k[i] = float(c.k[i]); k.fms[i] = float(c.fms[i]); }
        k.alpha = float(c.alpha);
        k.multipleScattering = c.multipleScattering;
        k.eAvg = float(c.eAvg);
        for (int i = 0; i < kernel::kAlbedoMu; ++i) k.eRow[i] = float(c.eRow[i]);
    }

    /// The kernel's texture of an engine texture (an image or a spectral texture's colors), added once per texture. A spectral texture
    /// comes first, as in Lambertian::albedoAt.
    int32_t AddTexture(const Texture2D* tex, const SpectralTexture* stex, KernelSceneHost& out, std::map<const void*, int32_t>& known) {
        const void* key = stex ? static_cast<const void*>(stex) : static_cast<const void*>(tex);
        if (!key) return -1;
        const auto it = known.find(key);
        if (it != known.end()) return it->second;
        kernel::KTexture k{};
        if (stex) {
            k.kind = kernel::kTexLinearRgb;
            k.width = uint32_t(stex->width());
            k.height = uint32_t(stex->height());
            k.offset = uint32_t(out.texelsF.size());
            out.texelsF.insert(out.texelsF.end(), stex->rgbTexels().begin(), stex->rgbTexels().end());
        }
        else {
            k.kind = kernel::kTexSrgb8;
            k.width = uint32_t(tex->width());
            k.height = uint32_t(tex->height());
            k.offset = uint32_t(out.texels8.size());
            out.texels8.insert(out.texels8.end(), tex->rgba8().begin(), tex->rgba8().end());
        }
        const int32_t index = int32_t(out.textures.size());
        out.textures.push_back(k);
        known[key] = index;
        return index;
    }

    /// What a light emits, for the kernel (KEmission): the RGB build's radiance spectrum.rgb() x scale; the spectral build's spectrum
    /// (its 1 nm table if it has one, else its RGB) and the scale apart, as the engine multiplies them at each wavelength.
    kernel::KEmission PackEmission(const EmissionSpectrum& spectrum, Real scale, KernelSceneHost& out) {
        kernel::KEmission e{};
        e.lut = -1;
        e.scale = 1.0f;
#if defined(RAYT_SPECTRAL_MODE)
        for (int c = 0; c < 3; ++c) e.rgb[c] = float(spectrum.rgb()[c]);
        e.scale = float(scale);
        if (spectrum.lut().size() == size_t(kernel::kLutNodes)) {
            e.lut = int32_t(out.specLuts.size() / size_t(kernel::kLutNodes));
            for (Real v : spectrum.lut()) out.specLuts.push_back(float(v));
        }
#else
        (void)out;
        const Vector3 rgb = spectrum.rgb() * scale;
        for (int c = 0; c < 3; ++c) e.rgb[c] = float(rgb[c]);
#endif
        return e;
    }

    /// The luminance of what a light emits (the lights are chosen by it).
    float EmissionLuminance(const kernel::KEmission& e) { return (0.2126f * e.rgb[0] + 0.7152f * e.rgb[1] + 0.0722f * e.rgb[2]) * e.scale; }

    /// Reasons a diffuse material cannot be modeled (empty: it can).
    std::string DiffuseLimits(const MaterialSpec& m) {
        if (m.fadingDye || !m.fadingSeries.empty()) return "fading";
        return "";
    }

    // ---- the CPU kernel renderer: Embree in float, OpenMP over rows, the same tracePath as the GPU ----

    /// Geometry ids in the Embree scene: the triangles, then the spheres (user geometry).
    constexpr unsigned kEmbreeTriangles = 0, kEmbreeSpheres = 1;

    struct EmbreeTracer {
        RTCScene scene;
        uint32_t numTriangles;   ///< a sphere i is reported as primitive numTriangles + i, as the kernel numbers them
        kernel::KHit closest(const kernel::V3& o, const kernel::V3& d, float tmin, float tmax) const {
            RTCRayHit rh;
            rh.ray.org_x = o.x; rh.ray.org_y = o.y; rh.ray.org_z = o.z;
            rh.ray.dir_x = d.x; rh.ray.dir_y = d.y; rh.ray.dir_z = d.z;
            rh.ray.tnear = tmin; rh.ray.tfar = tmax;
            rh.ray.time = 0.0f; rh.ray.mask = 0xffffffffu; rh.ray.id = 0; rh.ray.flags = 0;
            rh.hit.geomID = RTC_INVALID_GEOMETRY_ID;
            rh.hit.instID[0] = RTC_INVALID_GEOMETRY_ID;
            rtcIntersect1(scene, &rh);
            if (rh.hit.geomID == RTC_INVALID_GEOMETRY_ID) return { 0.0f, 0.0f, 0.0f, kernel::kNoHit };
            if (rh.hit.geomID == kEmbreeSpheres) return { rh.ray.tfar, 0.0f, 0.0f, numTriangles + rh.hit.primID };
            return { rh.ray.tfar, rh.hit.u, rh.hit.v, rh.hit.primID };
        }
        bool occluded(const kernel::V3& o, const kernel::V3& d, float tmin, float tmax) const {
            RTCRay r;
            r.org_x = o.x; r.org_y = o.y; r.org_z = o.z;
            r.dir_x = d.x; r.dir_y = d.y; r.dir_z = d.z;
            r.tnear = tmin; r.tfar = tmax;
            r.time = 0.0f; r.mask = 0xffffffffu; r.id = 0; r.flags = 0;
            rtcOccluded1(scene, &r);
            return r.tfar < 0.0f;   // Embree sets tfar = -inf on a hit
        }
    };

    void GpuProgress(uint32_t done, uint32_t total) {
        if (done % 8 == 0 || done == total) std::cout << "\rProgress: " << done << "/" << total << " samples per pixel" << std::flush;
    }

    // ---- spheres as Embree user geometry: the box and the test are the kernel's (Kernel/Lights.hpp), as OptiX's programs ----
    void SphereBounds(const RTCBoundsFunctionArguments* args) {
        const kernel::KSphere& sp = static_cast<const kernel::KSphere*>(args->geometryUserPtr)[args->primID];
        float lo[3], hi[3];
        kernel::sphereBounds(sp, lo, hi);
        RTCBounds& b = *args->bounds_o;
        b.lower_x = lo[0]; b.lower_y = lo[1]; b.lower_z = lo[2];
        b.upper_x = hi[0]; b.upper_y = hi[1]; b.upper_z = hi[2];
    }

    void SphereIntersect(const RTCIntersectFunctionNArguments* args) {
        if (args->N != 1 || !args->valid[0]) return;   // rtcIntersect1 only
        const kernel::KSphere& sp = static_cast<const kernel::KSphere*>(args->geometryUserPtr)[args->primID];
        RTCRayHit& rh = *reinterpret_cast<RTCRayHit*>(args->rayhit);
        float t;
        if (!kernel::intersectSphere(kernel::V3(rh.ray.org_x, rh.ray.org_y, rh.ray.org_z), kernel::V3(rh.ray.dir_x, rh.ray.dir_y, rh.ray.dir_z),
                kernel::V3(sp.center.x, sp.center.y, sp.center.z), sp.radius, rh.ray.tnear, rh.ray.tfar, t)) return;
        rh.ray.tfar = t;
        rh.hit.u = 0.0f; rh.hit.v = 0.0f;
        rh.hit.Ng_x = 0.0f; rh.hit.Ng_y = 0.0f; rh.hit.Ng_z = 0.0f;   // not read: the kernel computes the normal
        rh.hit.primID = args->primID;
        rh.hit.geomID = args->geomID;
        rh.hit.instID[0] = RTC_INVALID_GEOMETRY_ID;
    }

    void SphereOccluded(const RTCOccludedFunctionNArguments* args) {
        if (args->N != 1 || !args->valid[0]) return;   // rtcOccluded1 only
        const kernel::KSphere& sp = static_cast<const kernel::KSphere*>(args->geometryUserPtr)[args->primID];
        RTCRay& r = *reinterpret_cast<RTCRay*>(args->ray);
        float t;
        if (kernel::intersectSphere(kernel::V3(r.org_x, r.org_y, r.org_z), kernel::V3(r.dir_x, r.dir_y, r.dir_z),
                kernel::V3(sp.center.x, sp.center.y, sp.center.z), sp.radius, r.tnear, r.tfar, t))
            r.tfar = -std::numeric_limits<float>::infinity();
    }

    /// The triangles (robust, high-quality build) and the spheres (user geometry) of a kernel scene in an Embree scene, released
    /// with this object.
    struct EmbreeScene {
        RTCScene scene = nullptr;
        bool build(const kernel::KScene& s, std::string& why) {
            RTCDevice device = detail::embreeDevice();
            if (!device) { why = "Embree: rtcNewDevice failed"; return false; }
            scene = rtcNewScene(device);
            rtcSetSceneFlags(scene, RTC_SCENE_FLAG_ROBUST);
            rtcSetSceneBuildQuality(scene, RTC_BUILD_QUALITY_HIGH);
            if (s.numTriangles > 0) {
                RTCGeometry geom = rtcNewGeometry(device, RTC_GEOMETRY_TYPE_TRIANGLE);
                // Copied into buffers Embree allocates (it reads vertices 16 bytes at a time and pads its own buffers for that).
                float* vb = static_cast<float*>(rtcSetNewGeometryBuffer(geom, RTC_BUFFER_TYPE_VERTEX, 0, RTC_FORMAT_FLOAT3, 3 * sizeof(float), s.numVertices));
                memcpy(vb, s.positions, size_t(s.numVertices) * sizeof(kernel::KFloat3));
                unsigned* ib = static_cast<unsigned*>(rtcSetNewGeometryBuffer(geom, RTC_BUFFER_TYPE_INDEX, 0, RTC_FORMAT_UINT3, 3 * sizeof(unsigned), s.numTriangles));
                memcpy(ib, s.indices, size_t(s.numTriangles) * 3 * sizeof(unsigned));
                rtcCommitGeometry(geom);
                rtcAttachGeometryByID(scene, geom, kEmbreeTriangles);
                rtcReleaseGeometry(geom);
            }
            if (s.numSpheres > 0) {
                RTCGeometry geom = rtcNewGeometry(device, RTC_GEOMETRY_TYPE_USER);
                rtcSetGeometryUserPrimitiveCount(geom, s.numSpheres);
                rtcSetGeometryUserData(geom, const_cast<kernel::KSphere*>(s.spheres));
                rtcSetGeometryBoundsFunction(geom, &SphereBounds, nullptr);
                rtcSetGeometryIntersectFunction(geom, &SphereIntersect);
                rtcSetGeometryOccludedFunction(geom, &SphereOccluded);
                rtcCommitGeometry(geom);
                rtcAttachGeometryByID(scene, geom, kEmbreeSpheres);
                rtcReleaseGeometry(geom);
            }
            rtcCommitScene(scene);
            return true;
        }
        ~EmbreeScene() { if (scene) rtcReleaseScene(scene); }
    };

    /// An Embree tracer that also writes down every query: closest hits as they are, shadow queries as a hit (prim 0) or none.
    struct RecordingTracer {
        EmbreeTracer base;
        std::vector<kernel::KRay>* rays;
        std::vector<kernel::KHit>* hits;
        std::vector<uint8_t>* shadow;
        kernel::KHit closest(const kernel::V3& o, const kernel::V3& d, float tmin, float tmax) const {
            const kernel::KHit h = base.closest(o, d, tmin, tmax);
            rays->push_back({ { o.x, o.y, o.z }, { d.x, d.y, d.z }, tmin, tmax });
            hits->push_back(h);
            shadow->push_back(0);
            return h;
        }
        bool occluded(const kernel::V3& o, const kernel::V3& d, float tmin, float tmax) const {
            const bool blocked = base.occluded(o, d, tmin, tmax);
            rays->push_back({ { o.x, o.y, o.z }, { d.x, d.y, d.z }, tmin, tmax });
            hits->push_back({ 0.0f, 0.0f, 0.0f, blocked ? 0u : kernel::kNoHit });
            shadow->push_back(1);
            return blocked;
        }
    };

} // namespace

bool RecordPathRays(const kernel::KScene& s, std::vector<kernel::KRay>& rays, std::vector<kernel::KHit>& hits, std::vector<uint8_t>& shadow, std::string& why) {
    EmbreeScene es;
    if (!es.build(s, why)) return false;
    rays.clear(); hits.clear(); shadow.clear();
    const RecordingTracer tracer{ EmbreeTracer{ es.scene, s.numTriangles }, &rays, &hits, &shadow };
    for (uint32_t y = 0; y < s.height; ++y)
        for (uint32_t x = 0; x < s.width; ++x)
            for (uint32_t k = 0; k < s.spp; ++k) kernel::tracePath(s, tracer, x, y, k);
    return true;
}

bool KernelRayAovs(const kernel::KScene& s, const std::vector<kernel::KRay>& rays, std::vector<kernel::KAov>& aovs, std::vector<uint32_t>& firstMaterial,
    std::string& why) {
    EmbreeScene es;
    if (!es.build(s, why)) return false;
    const EmbreeTracer tracer{ es.scene, s.numTriangles };
    aovs.assign(rays.size(), kernel::KAov{});
    firstMaterial.assign(rays.size(), kernel::kNoHit);
    for (size_t i = 0; i < rays.size(); ++i) {
        const kernel::V3 o(rays[i].o.x, rays[i].o.y, rays[i].o.z), d(rays[i].d.x, rays[i].d.y, rays[i].d.z);
        const kernel::KHit h = tracer.closest(o, d, 0.0f, kernel::kFloatMax);
        if (h.prim != kernel::kNoHit) firstMaterial[i] = h.prim < s.numTriangles ? s.triMaterial[h.prim] : s.spheres[h.prim - s.numTriangles].material;
        kernel::Pcg32 rng = kernel::Pcg32::forSample(s.seed, uint32_t(i), 0);
        kernel::Wavelengths wl;
        kernel::samplePathWavelengths(rng, wl);
        kernel::traceRay(s, tracer, wl, rng, o, d, &aovs[i]);
    }
    return true;
}

bool RenderKernelCpu(const kernel::KScene& s, std::vector<float>& mean, std::string& why, bool progress, std::vector<float>* albedo, std::vector<float>* normal) {
    EmbreeScene es;
    if (!es.build(s, why)) return false;
    const EmbreeTracer tracer{ es.scene, s.numTriangles };
    const size_t floats = size_t(s.width) * s.height * 3;
    mean.assign(floats, 0.0f);
    const bool aovs = albedo && normal;
    if (aovs) { albedo->assign(floats, 0.0f); normal->assign(floats, 0.0f); }
    std::atomic<int> rows{ 0 };
#pragma omp parallel for schedule(dynamic, 1)
    for (int y = 0; y < int(s.height); ++y) {
        for (uint32_t x = 0; x < s.width; ++x) {
            // Summed sample by sample in float, in the same order as the GPU accumulates its launches.
            kernel::V3 sum(0.0f), sumA(0.0f), sumN(0.0f);
            for (uint32_t k = 0; k < s.spp; ++k) {
                kernel::KAov aov{};
                sum += kernel::tracePath(s, tracer, x, uint32_t(y), k, aovs ? &aov : nullptr);
                if (aov.valid) {
                    sumA += kernel::V3(aov.albedo[0], aov.albedo[1], aov.albedo[2]);
                    sumN += kernel::V3(aov.normal[0], aov.normal[1], aov.normal[2]);
                }
            }
            const size_t i = (size_t(y) * s.width + x) * 3;
            const kernel::V3 m = sum / float(s.spp);
            mean[i] = m.x; mean[i + 1] = m.y; mean[i + 2] = m.z;
            if (aovs) {
                const kernel::V3 a = sumA / float(s.spp), n = sumN / float(s.spp);
                (*albedo)[i] = a.x; (*albedo)[i + 1] = a.y; (*albedo)[i + 2] = a.z;
                (*normal)[i] = n.x; (*normal)[i + 1] = n.y; (*normal)[i + 2] = n.z;
            }
        }
        const int done = ++rows;
        if (progress && (done % 16 == 0 || done == int(s.height))) {
#pragma omp critical
            std::cout << "\rProgress: " << done << "/" << s.height << " rows" << std::flush;
        }
    }
    if (progress) std::cout << std::endl;
    return true;
}

bool RenderKernelGpu(const kernel::KScene& s, std::vector<float>& mean, std::string& why, bool progress, bool* unavailable, std::string* device,
    std::vector<float>* albedo, std::vector<float>* normal) {
    if (unavailable) *unavailable = false;
    const gpu::Module* mod = gpu::LoadModule(why);
    if (!mod) { if (unavailable) *unavailable = true; why = "no GPU module: " + why; return false; }
    RaytGpuInfo info{};
    if (mod->query(&info) != 0) { if (unavailable) *unavailable = true; why = std::string("no usable GPU: ") + info.error; return false; }
    if (device) *device = std::string(info.name) + " (compute capability " + std::to_string(info.computeMajor) + "." + std::to_string(info.computeMinor) +
        ", OptiX, " + (info.fastMath ? "fast math" : "IEEE float, no implicit FMA") + ")";
    const size_t floats = size_t(s.width) * s.height * 3;
    mean.assign(floats, 0.0f);
    const bool aovs = albedo && normal;
    if (aovs) { albedo->assign(floats, 0.0f); normal->assign(floats, 0.0f); }
    char err[512] = {};
    if (mod->render(&s, mean.data(), aovs ? albedo->data() : nullptr, aovs ? normal->data() : nullptr, progress ? &GpuProgress : nullptr, err, int(sizeof(err))) != 0) {
        why = err;
        return false;
    }
    if (progress) std::cout << std::endl;
    return true;
}

bool PackEnvironment(const EnvLight* envLight, KernelSceneHost& out) {
    const EnvMap* map = envLight ? envLight->envMap() : nullptr;
    const Distribution2D* dist = map ? map->distribution() : nullptr;
    if (!map || !map->image().isValid() || !dist) return false;
    const Image& img = map->image();
    const int w = img.width(), h = img.height();
    out.envPixels.resize(size_t(w) * size_t(h) * 3);
    for (int y = 0; y < h; ++y)
        for (int x = 0; x < w; ++x) {
            const Vector3& c = img.at(x, y);   // floats from the file, held as doubles: converting back is exact
            float* p = &out.envPixels[(size_t(y) * size_t(w) + size_t(x)) * 3];
            p[0] = float(c.x); p[1] = float(c.y); p[2] = float(c.z);
        }
    out.envMarginalFunc = dist->pMarginal->func;
    out.envMarginalCdf = dist->pMarginal->cdf;
    out.header.envMarginalInt = dist->pMarginal->funcInt;
    out.envCondFunc.clear(); out.envCondCdf.clear(); out.envCondInt.clear();
    for (int y = 0; y < h; ++y) {
        const Distribution1D& row = *dist->pConditionalV[size_t(y)];
        out.envCondFunc.insert(out.envCondFunc.end(), row.func.begin(), row.func.end());
        out.envCondCdf.insert(out.envCondCdf.end(), row.cdf.begin(), row.cdf.end());
        out.envCondInt.push_back(row.funcInt);
    }
    out.header.envWidth = uint32_t(w);
    out.header.envHeight = uint32_t(h);
    out.header.envScale = float(envLight->scale());
    return true;
}

kernel::KScene KernelSceneHost::view() const {
    kernel::KScene s = header;
    s.positions = positions.data();
    s.normals = normals.data();
    s.indices = indices.data();
    s.faceNormals = faceNormals.data();
    s.triMaterial = triMaterial.data();
    s.triLight = triLight.data();
    s.triSmooth = triSmooth.data();
    s.materials = materials.data();
    s.spheres = spheres.data();
    s.lights = lights.data();
    s.lightCdf = lightCdf.data();
    s.lensSurfaces = lensSurfaces.data();
    s.lensPupil = lensPupil.data();
    s.lensBladeNormals = lensBladeNormals.data();
    s.media = media.data();
    s.uvs = uvs.data();
    s.textures = textures.data();
    s.texels8 = texels8.data();
    s.texelsF = texelsF.data();
    s.srgbLut = srgbLut.data();
    s.numTextures = uint32_t(textures.size());
    s.numTexels8 = uint32_t(texels8.size());
    s.numTexelsF = uint32_t(texelsF.size());
    s.specBasis = specBasis.data();
    s.specD65 = specD65.data();
    s.specSensor = specSensor.data();
    s.specLuts = specLuts.data();
    s.numSpecLuts = uint32_t(specLuts.size() / size_t(kernel::kLutNodes));
    s.phaseF = phaseF.data();
    s.phaseCdf = phaseCdf.data();
    s.numMedia = uint32_t(media.size());
    s.numPhaseNodes = uint32_t(phaseF.size());
    s.envPixels = envPixels.data();
    s.envMarginalFunc = envMarginalFunc.data();
    s.envMarginalCdf = envMarginalCdf.data();
    s.envCondFunc = envCondFunc.data();
    s.envCondCdf = envCondCdf.data();
    s.envCondInt = envCondInt.data();
    s.numVertices = uint32_t(positions.size());
    s.numTriangles = uint32_t(triMaterial.size());
    s.numSpheres = uint32_t(spheres.size());
    s.numMaterials = uint32_t(materials.size());
    s.numLights = uint32_t(lights.size());
    return s;
}

bool PackKernelScene(const SceneDescription& d, const std::map<std::string, const Material*>& engineMaterials, const EnvLight* envLight, const Camera& camera,
    const CliOptions& opt,
    int width, int height, KernelSceneHost& out, std::string& why) {
    std::vector<std::string> missing;
    out = KernelSceneHost{};
    out.srgbLut.assign(Texture2D::srgbToLinear().begin(), Texture2D::srgbToLinear().end());
#if defined(RAYT_SPECTRAL_MODE)
    // the engine's spectral tables, in float: the RGB basis, D65 and the film's response
    {
        const auto& basis = color::detail::rgbBasis();
        for (int c = 0; c < 3; ++c)
            for (int j = 0; j < kernel::kBasisNodes; ++j) out.specBasis.push_back(float(basis.P[size_t(c)][size_t(j)]));
        for (Real v : color::kD65_SPD) out.specD65.push_back(float(v));
        for (const Vector3& w : color::detail::sensorTable().weights)
            for (int c = 0; c < 3; ++c) out.specSensor.push_back(float(w[c]));
        if (color::cameraResponse().active) missing.push_back("--camera-response (the film's response is the CIE observer's)");
    }
#endif

    // ---- camera: a pinhole, a thin lens or a real lens, as the engine's Camera holds it ----
    {
        kernel::CameraParams<Real> c{};
        std::vector<kernel::LensSurface<Real>> surfaces;
        std::vector<Real> pupil, bladeNormals;
        std::string limit;
        if (!camera.kernelParams(c, surfaces, pupil, bladeNormals, limit)) missing.push_back("the camera: " + limit);
        else {
            kernel::KCamera& k = out.header.camera;
            k.type = c.type;
            for (int i = 0; i < 3; ++i) {
                k.origin[i] = float(c.origin[i]); k.lowerLeft[i] = float(c.lowerLeft[i]); k.horizontal[i] = float(c.horizontal[i]); k.vertical[i] = float(c.vertical[i]);
                k.u[i] = float(c.u[i]); k.v[i] = float(c.v[i]); k.w[i] = float(c.w[i]);
            }
            k.lensRadius = float(c.lensRadius);
            k.blades = c.blades;
            k.bladeRotation = float(c.bladeRotation);
            k.bladeRadius = float(c.bladeRadius);
            k.numSurfaces = c.numSurfaces;
            k.numBands = c.numBands;
            k.stopBlades = c.stopBlades;
            k.filmZ = float(c.filmZ); k.filmW = float(c.filmW); k.filmH = float(c.filmH); k.filmRadius = float(c.filmRadius);
            k.centreIrradiance = float(c.centreIrradiance); k.frontPrincipalZ = float(c.frontPrincipalZ);
            k.stopScale = float(c.stopScale); k.apothemPerRadius = float(c.apothemPerRadius);
            for (const kernel::LensSurface<Real>& s : surfaces)
                out.lensSurfaces.push_back({ float(s.radius), float(s.z), float(s.apertureRadius), float(s.nBehind), s.kind });
            for (Real v : pupil) out.lensPupil.push_back(float(v));
            for (Real v : bladeNormals) out.lensBladeNormals.push_back(float(v));
        }
    }

    // ---- environment (the engine's EnvLight: its map, its sampling distribution, its scale) and point lights ----
    if (d.environment.type != EnvironmentSpec::Type::None && !PackEnvironment(envLight, out)) missing.push_back("the engine's environment is not available");

    // ---- materials ----
    std::map<std::string, uint32_t> index;
    std::map<const void*, int32_t> textureIndex;   // an engine texture's index among the kernel's
    std::map<std::string, const MaterialSpec*> specs;
    for (const auto& [name, m] : d.materials) {
        kernel::KMaterial km{};
        km.medium = -1;
        km.texture = -1;
        if (m.type == MaterialSpec::Type::Diffuse) {
            const std::string limit = DiffuseLimits(m);
            if (!limit.empty()) { missing.push_back("material \"" + name + "\": " + limit); continue; }
            // the albedo (a measured curve's color under D65) and the texture as the engine's Lambertian holds them
            const auto it = engineMaterials.find(name);
            const Lambertian* lam = it == engineMaterials.end() ? nullptr : dynamic_cast<const Lambertian*>(it->second);
            if (!lam) { missing.push_back("material \"" + name + "\": the engine's diffuse material is not available"); continue; }
            Vector3 albedo(0.0);
            const Texture2D* tex = nullptr;
            const SpectralTexture* stex = nullptr;
            std::string why2;
            if (!lam->kernelParams(albedo, tex, stex, why2)) { missing.push_back("material \"" + name + "\": " + why2); continue; }
            km.type = kernel::kMatDiffuse;
            km.albedo[0] = float(albedo.x); km.albedo[1] = float(albedo.y); km.albedo[2] = float(albedo.z);
            km.texture = AddTexture(tex, stex, out, textureIndex);
        }
        else if (m.type == MaterialSpec::Type::Emission) {
            EmissionSpectrum spectrum;
            if (!MakeEmissionSpectrum(m.spectrum, spectrum)) { missing.push_back("material \"" + name + "\": its spectrum cannot be read"); continue; }
            km.type = kernel::kMatEmission;
            km.twoSided = m.twoSided ? 1u : 0u;
            km.emission = PackEmission(spectrum, Real(m.radiance), out);   // DiffuseLight: the spectrum times the radiance
        }
        else if (m.type == MaterialSpec::Type::Conductor) {
            // The engine derives the RGB index from the metal's table (and divides it by a surrounding medium's index): read it from there.
            const auto it = engineMaterials.find(name);
            const RoughConductor* rc = it == engineMaterials.end() ? nullptr : dynamic_cast<const RoughConductor*>(it->second);
            if (!rc) { missing.push_back("material \"" + name + "\": the engine's conductor is not available"); continue; }
#if defined(RAYT_SPECTRAL_MODE)
            missing.push_back("material \"" + name + "\": a conductor in the spectral build");
            continue;
#else
            kernel::ConductorParams<Real> c{};
            std::string limit;
            if (!rc->kernelParams(c, limit)) { missing.push_back("material \"" + name + "\": a conductor with " + limit); continue; }
            km.type = kernel::kMatConductor;
            ToFloat(c, km.conductor);
#endif
        }
        else if (m.type == MaterialSpec::Type::Layered) {
            // The coat and its base as the engine built them (the base conductor in the coat's medium).
            const auto it = engineMaterials.find(name);
            const LayeredCoat* lc = it == engineMaterials.end() ? nullptr : dynamic_cast<const LayeredCoat*>(it->second);
            if (!lc) { missing.push_back("material \"" + name + "\": the engine's layered material is not available"); continue; }
#if defined(RAYT_SPECTRAL_MODE)
            missing.push_back("material \"" + name + "\": a layered material in the spectral build");
            continue;
#else
            kernel::LayeredParams<Real> lp{};
            Vector3 albedo(0.0);
            kernel::ConductorParams<Real> c{};
            std::string limit;
            if (!lc->kernelParams(lp, albedo, c, limit)) { missing.push_back("material \"" + name + "\": a layered material with " + limit); continue; }
            km.type = kernel::kMatLayered;
            kernel::LayeredParams<float>& k = km.layered;
            k.ior = float(lp.ior);
            k.alpha = float(lp.alpha);
            for (int i = 0; i < 3; ++i) k.sigma[i] = float(lp.sigma[i]);
            k.samples = lp.samples;
            k.maxDepth = lp.maxDepth;
            k.conductorBase = lp.conductorBase;
            k.absorbing = lp.absorbing;
            km.albedo[0] = float(albedo.x); km.albedo[1] = float(albedo.y); km.albedo[2] = float(albedo.z);
            if (lp.conductorBase) ToFloat(c, km.conductor);
#endif
        }
        else if (m.type == MaterialSpec::Type::Dielectric) {
            const auto it = engineMaterials.find(name);
            const Dielectric* de = it == engineMaterials.end() ? nullptr : dynamic_cast<const Dielectric*>(it->second);
            if (!de) { missing.push_back("material \"" + name + "\": the engine's dielectric is not available"); continue; }
#if defined(RAYT_SPECTRAL_MODE)
            missing.push_back("material \"" + name + "\": a dielectric in the spectral build");
            continue;
#else
            kernel::DielectricParams<Real> c{};
            std::string limit;
            if (!de->kernelParams(c, limit)) { missing.push_back("material \"" + name + "\": a dielectric with " + limit); continue; }
            km.type = kernel::kMatDielectric;
            km.dielectric.ior = float(c.ior);
            km.dielectric.alpha = float(c.alpha);
            km.dielectric.smooth = c.smooth;
            km.dielectric.nullInterface = c.nullInterface;
            // a participating medium inside (jade, wax, milk, marble, a cloud): its coefficients, phase function and density field
            if (const Medium* inside = de->mediumInside()) {
                kernel::MediumParams<Real> mp{};
                std::vector<Real> tableF, tableCdf;
                if (!inside->kernelParams(mp, tableF, tableCdf, limit)) { missing.push_back("material \"" + name + "\": " + limit); continue; }
                kernel::KMedium k{};
                for (int i = 0; i < 3; ++i) { k.sigmaT[i] = float(mp.sigmaT[i]); k.sigmaS[i] = float(mp.sigmaS[i]); k.maskCenter[i] = float(mp.maskCenter[i]); }
                k.constant = mp.constant;
                k.phaseKind = mp.phaseKind;
                k.g1 = float(mp.g1); k.g2 = float(mp.g2); k.w = float(mp.w);
                k.tableOffset = uint32_t(out.phaseF.size());
                k.tableCount = mp.tableCount;
                k.tableStep = float(mp.tableStep);
                k.noise = mp.noise;
                k.frequency = float(mp.frequency);
                k.octaves = mp.octaves;
                k.lo = float(mp.lo); k.hi = float(mp.hi);
                k.seed = mp.seed;
                k.maskRadius = float(mp.maskRadius); k.maskStart = float(mp.maskStart);
                for (Real v : tableF) out.phaseF.push_back(float(v));
                for (Real v : tableCdf) out.phaseCdf.push_back(float(v));
                km.medium = int32_t(out.media.size());
                out.media.push_back(k);
            }
#endif
        }
        else { missing.push_back("material \"" + name + "\": only diffuse, conductor, dielectric, layered and emission materials"); continue; }
        // The denoiser's features as the engine's material reports them (its texture-free color; whether paths look through it).
        {
            const auto it = engineMaterials.find(name);
            if (it == engineMaterials.end() || !it->second) { missing.push_back("material \"" + name + "\": the engine's material is not available"); continue; }
            const Vector3 a = it->second->aovAlbedo(SurfaceInteraction{});
            km.aovAlbedo[0] = float(a.x); km.aovAlbedo[1] = float(a.y); km.aovAlbedo[2] = float(a.z);
            km.aovSpecular = it->second->isSpecular() ? 1u : 0u;
        }
        index[name] = uint32_t(out.materials.size());
        specs[name] = &m;
        out.materials.push_back(km);
    }

    // ---- objects ----
    std::vector<float> power;
    for (size_t k = 0; k < d.objects.size(); ++k) {
        const ObjectSpec& o = d.objects[k];
        const std::string what = "object " + std::to_string(k + 1);
        const auto mat = index.find(o.material);
        if (mat == index.end()) continue;   // its material was refused above (or the scene reader rejected it before)
        const bool emission = out.materials[mat->second].type == kernel::kMatEmission;
        if (glm::dot(o.velocity, o.velocity) > 0) { missing.push_back(what + ": motion"); continue; }
        switch (o.shape) {
        case ObjectSpec::Shape::Quad: {
            int32_t light = -1;
            if (emission && o.light != 0) {
                if (!std::isnan(o.polarizer)) { missing.push_back(what + ": a polarized light"); continue; }
                const kernel::KMaterial& km = out.materials[mat->second];
                kernel::KLight q{};
                q.type = kernel::kLightQuad;
                q.corner = F3(o.corner); q.edge1 = F3(o.edge1); q.edge2 = F3(o.edge2);
                q.normal = F3(glm::normalize(glm::cross(o.edge1, o.edge2)));
                q.area = float(glm::length(glm::cross(o.edge1, o.edge2)));
                q.emission = km.emission;
                q.twoSided = km.twoSided;
                light = int32_t(out.lights.size());
                out.lights.push_back(q);
                power.push_back(q.area * EmissionLuminance(q.emission) * (q.twoSided ? 2.0f : 1.0f));
            }
            AddQuad(o.corner, o.edge1, o.edge2, mat->second, light, out);
            break;
        }
        case ObjectSpec::Shape::Sphere: {
            // As the engine's Sphere (Scenes/FileScene.cpp): an analytic sphere, a light when it emits (unless "light": false).
            kernel::KSphere sp{};
            sp.center = F3(o.center);
            sp.radius = float(o.radius);
            sp.material = mat->second;
            sp.light = -1;
            if (emission && o.light != 0) {
                const kernel::KMaterial& km = out.materials[mat->second];
                kernel::KLight q{};
                q.type = kernel::kLightSphere;
                q.center = sp.center;
                q.radius = sp.radius;
                q.area = float(4.0 * constants::PI * double(o.radius) * double(o.radius));
                q.emission = km.emission;
                q.twoSided = km.twoSided;
                sp.light = int32_t(out.lights.size());
                out.lights.push_back(q);
                power.push_back(q.area * EmissionLuminance(q.emission) * (q.twoSided ? 2.0f : 1.0f));
            }
            out.spheres.push_back(sp);
            break;
        }
        case ObjectSpec::Shape::Mesh:
        case ObjectSpec::Shape::Lathe: {
            if (emission) { missing.push_back(what + ": an emitting mesh (only emitting quads and spheres)"); continue; }
            TriangleMesh mesh;
            if (o.shape == ObjectSpec::Shape::Mesh) {
                if (!o.cutout.empty()) { missing.push_back(what + ": a cutout"); continue; }
                std::string err;
                if (!io::loadMesh(o.file, mesh, &err)) { missing.push_back(what + ": " + o.file + ": " + err); continue; }
                const glm::dmat3 rotation(glm::rotate(glm::dmat4(1.0), glm::radians(Real(o.rotateDegrees)), Vector3(o.rotateAxis)));
                mesh.transform(rotation * Real(o.scale), Vector3(o.translate));   // as Scenes/FileScene.cpp
            }
            else {
                mesh = MakeLatheMesh(o.profile, o.segments);
                mesh.transform(glm::dmat3(1.0), Vector3(o.translate));   // as Scenes/FileScene.cpp
            }
            AddMesh(mesh, mat->second, out);
            break;
        }
        default:
            missing.push_back(what + ": only quads, spheres, meshes and lathes (no sea, hair or splats)");
        }
    }
    if (out.triMaterial.empty() && out.spheres.empty() && missing.empty()) missing.push_back("no geometry");

    // ---- point lights (Lights/PointLight.hpp, as Scenes/FileScene.cpp makes them): the intensity color x intensity, chosen by power 4 pi I ----
    for (const PointLightSpec& l : d.lights) {
        kernel::KLight q{};
        q.type = kernel::kLightPoint;
        q.center = F3(l.position);
        q.emission = PackEmission(EmissionSpectrum(RgbColor(l.color)), Real(l.intensity), out);   // PointLight::sampleLi: the spectrum times the intensity
        out.lights.push_back(q);
        power.push_back(4.0f * EmissionLuminance(q.emission));   // times pi below: 4 pi I
    }

    // ---- lights chosen by emitted power ----
    float total = 0;
    for (float p : power) total += p;
    out.lightCdf.assign(1, 0.0f);
    for (size_t i = 0; i < power.size(); ++i) {
        const float p = total > 0 ? power[i] / total : 1.0f / float(power.size());
        out.lightCdf.push_back(i + 1 == power.size() ? 1.0f : out.lightCdf.back() + p);
    }
    // The environment's share of the light samples, by emitted power as pbrt's PowerLightSampler weighs an infinite light: the
    // power that crosses the scene's bounding sphere, pi^2 r^2 L_avg, against pi A L of each light (once more for two-sided ones).
    // Each side keeps at least a tenth when both emit (any choice is unbiased; the engine's light sampler uses another rule).
    out.header.envSelect = 0.0f;
    if (out.header.envWidth > 0) {
        Vector3 lo(1e30), hi(-1e30);
        for (const kernel::KFloat3& p : out.positions) {
            lo = glm::min(lo, Vector3(p.x, p.y, p.z));
            hi = glm::max(hi, Vector3(p.x, p.y, p.z));
        }
        for (const kernel::KSphere& sp : out.spheres) {
            const Vector3 c(sp.center.x, sp.center.y, sp.center.z), r(std::abs(double(sp.radius)));
            lo = glm::min(lo, c - r);
            hi = glm::max(hi, c + r);
        }
        const double r2 = (out.positions.empty() && out.spheres.empty()) ? 1.0 : 0.25 * glm::dot(hi - lo, hi - lo);
        const double envPower = constants::PI * constants::PI * r2 * double(out.header.envScale) * double(envLight->envMap()->averageLuminance());
        const double lightPower = constants::PI * double(total);
        if (power.empty() || lightPower <= 0) out.header.envSelect = envPower > 0 ? 1.0f : 0.0f;
        else if (envPower > 0) out.header.envSelect = float(std::clamp(envPower / (envPower + lightPower), 0.1, 0.9));
    }

    // ---- options the kernel renderer does not model ----
    if (opt.stokes) missing.push_back("--stokes");
    if (opt.spectralStep > 0) missing.push_back("--spectral-image");
    if (opt.toon) missing.push_back("--toon");
    if (!opt.mask.empty() || opt.depthMap) missing.push_back("--mask / --depth-map");

    out.header.width = uint32_t(width);
    out.header.height = uint32_t(height);
    out.header.spp = uint32_t(std::max(opt.spp, 1));
    out.header.maxDepth = uint32_t(std::max(opt.maxDepth, 0));
    out.header.seed = uint64_t(opt.seed);
    out.header.mediaNee = opt.mediaNee ? 1u : 0u;
    out.header.volumeCap = uint32_t(std::max(opt.volumeCap, 0));

    if (!missing.empty()) {
        why.clear();
        for (const std::string& m : missing) why += "\n    - " + m;
        return false;
    }
    return true;
}

bool PackSceneFile(const std::string& path, const CliOptions& base, int width, int height, const std::function<void(SceneDescription&)>& edit,
    KernelSceneHost& out, std::string& why, const std::function<void(const SceneSetup&, const Environment&, const Camera&)>& engine) {
    std::vector<std::string> args;
    std::shared_ptr<const SceneDescription> loaded;
    if (!LoadSceneFile(path, args, loaded, why) || !loaded) { why = path + ": " + why; return false; }
    auto d = std::make_shared<SceneDescription>(*loaded);
    if (edit) edit(*d);
    CliOptions opt = base;
    {
        // what the scene file's options change in the picture (sampling the lights in media, the environment's file, the cap of
        // collisions); the caller's samples, depth and seed stay
        CliOptions fromFile;
        ApplySceneFileArgs(args, fromFile);
        opt.mediaNee = opt.mediaNee || fromFile.mediaNee;
        if (fromFile.env != CliOptions{}.env) opt.env = fromFile.env;
        opt.volumeCap = fromFile.volumeCap;
    }
    opt.scene = "file";
    opt.sceneFile = path;
    opt.sceneDescription = d;
    const SceneDef* def = FindScene("file");
    if (!def) { why = "the scene \"file\" is not registered"; return false; }
    SceneSetup setup;
    Environment env;
    std::shared_ptr<Camera> camera;
    {
        // The engine's scene build reports what it loads; a check has no use for that.
        struct Quiet {
            std::ostringstream sink;
            std::streambuf* old = std::cout.rdbuf(sink.rdbuf());
            ~Quiet() { std::cout.rdbuf(old); }
        } quiet;
        env = MakeEnvironment(opt, def->envKind(opt));
        const StdMaterials mats = MakeStandardMaterials(opt);
        SceneContext ctx{ opt, mats, env };
        if (def->build(ctx, setup)) { why = path + ": the engine could not build the scene"; return false; }
        camera = BuildSceneCamera(opt, setup, width, height);   // the camera a render builds (a lens, its stop and focus)
    }
    if (!camera) { why = path + ": the engine could not build the camera"; return false; }
    if (!PackKernelScene(*d, setup.namedMaterials, env.light.get(), *camera, opt, width, height, out, why)) return false;
    if (engine) engine(setup, env, *camera);
    return true;
}

int RenderOnKernel(const CliOptions& opt, const std::map<std::string, const Material*>& engineMaterials, const EnvLight* envLight, const Camera& camera,
    Film& film) {
    const char* tag = opt.device == "gpu" ? "[GPU]" : "[Kernel]";
    if (!opt.sceneDescription) {
        std::cerr << tag << " --device " << opt.device << " renders scene files only (GoLD_rayt scene.json --device " << opt.device << ")\n";
        return 1;
    }
    const int width = film.width(), height = film.height();
    KernelSceneHost host;
    std::string why;
    if (!PackKernelScene(*opt.sceneDescription, engineMaterials, envLight, camera, opt, width, height, host, why)) {
        std::cerr << tag << " the kernel renderer (docs/GPU.md) does not model:" << why << "\n" << tag << " render it with --device cpu\n";
        return 1;
    }
    const kernel::KScene s = host.view();
    std::cout << tag << " kernel scene: " << s.numTriangles << " triangles, " << s.numSpheres << " spheres, " << s.numMaterials << " materials, " << s.numLights << " lights"
        << (kernel::hasEnvironment(s) ? ", an environment of " + std::to_string(s.envWidth) + " x " + std::to_string(s.envHeight) + " (" +
            std::to_string(int(std::lround(100.0 * s.envSelect))) + " % of the light samples)" : std::string()) << "; " << width << " x " << height << ", " << s.spp << " spp, depth " << s.maxDepth << ", float\n";

    std::vector<float> mean, albedo, normal;
    // the denoiser's features, when --aov or --denoise asked for them (Film::enableAOVs)
    std::vector<float>* albedoOut = film.hasAOVs() ? &albedo : nullptr;
    std::vector<float>* normalOut = film.hasAOVs() ? &normal : nullptr;
    const auto t0 = std::chrono::steady_clock::now();
    if (opt.device == "cpu-kernel") {
        std::cout << tag << " on the CPU (" << omp_get_max_threads() << " threads, Embree in float)" << std::endl;
        if (!RenderKernelCpu(s, mean, why, true, albedoOut, normalOut)) { std::cerr << tag << " " << why << std::endl; return 1; }
    }
    else {
        std::string device;
        if (!RenderKernelGpu(s, mean, why, true, nullptr, &device, albedoOut, normalOut)) { std::cerr << std::endl << tag << " " << why << std::endl; return 1; }
        std::cout << tag << " on " << device << std::endl;
    }
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << tag << " rendered in " << seconds << " s (" << double(width) * height * s.spp / seconds / 1e6 << " M samples/s)\n";

    // Into the film: row 0 of the kernel is the bottom (t = 0), the film's is the top, as in PathIntegrator::render.
    size_t nonFinite = 0;
    const color::WhiteBalance& wb = color::whiteBalance();
    for (int y = 0; y < height; ++y)
        for (int x = 0; x < width; ++x) {
            const float* p = &mean[(size_t(y) * size_t(width) + size_t(x)) * 3];
            Vector3 c(p[0], p[1], p[2]);
            if (!std::isfinite(c.x) || !std::isfinite(c.y) || !std::isfinite(c.z)) { c = Vector3(0.0); ++nonFinite; }
            if (wb.active) c = wb.matrix * c;   // --wb (SpectrumToRGB applies it to every sample; it is linear, so the mean's is the same)
            film.setPixel(x, height - 1 - y, c);
            if (albedoOut) {
                const size_t i = (size_t(y) * size_t(width) + size_t(x)) * 3;
                film.setAOV(x, height - 1 - y, Vector3(albedo[i], albedo[i + 1], albedo[i + 2]), Vector3(normal[i], normal[i + 1], normal[i + 2]));
            }
        }
    if (nonFinite) std::cout << tag << " " << nonFinite << " pixels were not finite and were set to 0\n";
    return 0;
}

} // namespace rayt::cli
