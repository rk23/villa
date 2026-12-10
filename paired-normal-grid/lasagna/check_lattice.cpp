// Build with the include paths and libraries of test_growpatch_direction_field.
#include "vc/tracer/DirectionField.hpp"
#include <cmath>
#include <fstream>
#include <iostream>

int main() {
  const auto config =
      nlohmann::json::parse(std::ifstream("configs/pr-grid-lasagna.json"));
  const auto ct = vcr::zarr::openPyramidLevel("ct.zarr", 0, {});
  auto fields = vc::loadDirectionFields(config, ct.placement);
  std::array<vcr::zarr::OpenedArray, 3> channels;
  int axis = 0;
  for (const auto *name : {"x", "y", "z"}) {
    auto group = vcr::zarr::Group::open(
        std::string("lasagna-direction.zarr/") + name, {});
    channels[axis] = group.array("4");
    const auto &placement = channels[axis].placement;
    if (placement.scale != std::array<double, 3>{16., 16., 16.} ||
        placement.offset != std::array<double, 3>{0., 0., 0.}) {
      std::cerr << "unexpected native channel placement\n";
      return 1;
    }
    ++axis;
  }
  const auto &seed = config.at("seed_anchor_xyz");
  int samples = 0;
  for (int delta = -30; delta <= 30; ++delta) {
    for (double fraction : {0.0, 0.49, 0.5, 0.99}) {
      for (int component = 0; component < 3; ++component) {
        cv::Vec3d xyz{seed[0].get<double>(), seed[1].get<double>(),
                      seed[2].get<double>()};
        xyz[component] += delta + fraction;
        std::array<int64_t, 3> index;
        for (int i = 0; i < 3; ++i)
          index[i] = static_cast<int64_t>(std::floor(xyz[2 - i] / 16.0 + 0.5));
        cv::Vec3d native;
        double confidence = 0.;
        if (!fields.at(0).sample(xyz, native, confidence) || confidence != 1.)
          return 2;
        for (size_t i = 0; i < channels.size(); ++i) {
          uint8_t expected = 0;
          channels[i].array->read_points(index.data(), 1, &expected);
          if (std::abs((static_cast<double>(expected) - 128.) / 127. -
                       native[i]) > 1e-12)
            return 3;
        }
        ++samples;
      }
    }
  }
  fields.at(0).rethrowReadError();
  std::cout
      << "{\"native_component_placements_checked\":3,\"scale_zyx\":[16,16,16],"
         "\"offset_zyx\":[0,0,0],\"native_xyz_samples_matching_score_index\":"
      << samples << "}" << std::endl;
}
