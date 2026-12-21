#pragma once

#include <string>

#include <ankerl/unordered_dense.h>

#include <xoos/types/int.h>

namespace xoos::alignment_metrics {

enum class AltType : u8 {
  kSubstitution = 1,
  kInsertion = 2,
  kDeletion = 4
};

struct AltAllele {
  AltType type;
  std::string sequence;
  bool operator==(const AltAllele&) const = default;
};

struct AltAlleleHash {
  size_t operator()(const AltAllele& allele) const noexcept;
};

/**
 * An alternate allele observed at one position in a homopolymer.
 */
struct HpAltAllele {
  u8 relative_position{};
  AltType type{};
  u32 length{};
  bool operator==(const HpAltAllele&) const = default;
};

struct HpAltAlleleHash {
  size_t operator()(const HpAltAllele& allele) const noexcept;
};

}  // namespace xoos::alignment_metrics
