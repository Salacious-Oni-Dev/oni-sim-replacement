// A synthetic disease table in `DiseaseTable::Load`'s wire format, shared by gastest (which
// loads it into a `DiseaseTable` directly) and vftest (which sends it to the DLL as
// `Disease_CreateTable`), so the two suites cannot drift apart on what "an inert table" means.
#pragma once

#include <cstdint>
#include <limits>
#include <vector>

// A disease table built to order. The blob layout is `DiseaseTable::Load`'s: an 8-byte header,
// then per disease a length-prefixed name, a 76-byte fixed part that BEGINS with the id hash,
// and `element_count` 29-byte growth records.
//
// Every growth row here is deliberately INERT -- diffusion always permitted, growth and decay
// exactly neutral -- so that a count that moves has been moved by the pair sweep and by
// nothing else. A germ conservation check against a table that also grows germs would be
// checking two things and able to prove neither.
inline std::vector<uint8_t> MakeDiseaseBlob(const std::vector<float>& strengths, int32_t elements) {
  std::vector<uint8_t> b;
  auto put_i32 = [&b](int32_t v) {
    const uint8_t* p = reinterpret_cast<const uint8_t*>(&v);
    b.insert(b.end(), p, p + 4);
  };
  auto put_f32 = [&b](float v) {
    const uint8_t* p = reinterpret_cast<const uint8_t*>(&v);
    b.insert(b.end(), p, p + 4);
  };
  put_i32(static_cast<int32_t>(strengths.size()));
  put_i32(elements);
  for (size_t i = 0; i < strengths.size(); ++i) {
    const char name[5] = {'D', static_cast<char>('0' + static_cast<int>(i)), 'x', 'x', '\0'};
    put_i32(4);
    b.insert(b.end(), name, name + 4);
    // --- the 76-byte fixed part, starting at the id hash ---
    put_i32(1000 + static_cast<int32_t>(i));   // id_hash
    put_f32(strengths[i]);                     // strength
    // temperature_range: 293 K lands between minGrowth and maxGrowth, the one band that
    // returns a factor of exactly 1 without reading a half-life at all.
    put_f32(0.0f); put_f32(100.0f); put_f32(400.0f); put_f32(500.0f);
    for (int k = 0; k < 4; ++k) put_f32(std::numeric_limits<float>::infinity());
    for (int k = 0; k < 4; ++k) put_f32(0.0f);   // pressure_range, unread by these kernels
    for (int k = 0; k < 4; ++k) put_f32(0.0f);   // pressure_half_lives, likewise
    put_f32(0.0f);                               // radiation_kill_rate
    // --- growth, 29 bytes per element ---
    for (int32_t e = 0; e < elements; ++e) {
      put_f32(0.0f);                                          // underPopulationDeathRate
      put_f32(std::numeric_limits<float>::infinity());        // populationHalfLife
      put_f32(std::numeric_limits<float>::infinity());        // overPopulationHalfLife
      put_f32(1.0f);                                          // diffusionScale
      put_f32(0.0f);                                          // minCountPerKG
      put_f32(1e30f);                                         // maxCountPerKG
      put_i32(0);                                             // minDiffusionCount
      b.push_back(0);                                         // minDiffusionInfestationTickCount
    }
  }
  return b;
}
