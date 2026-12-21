#include "core/read-homopolymer-profile.h"

#include <algorithm>
#include <functional>
#include <utility>

#include <xoos/util/hash.h>

namespace xoos::alignment_metrics {

size_t HpAltAlleleHash::operator()(const HpAltAllele& allele) const noexcept {
  return util::hash::HashCombine(std::hash<u8>()(allele.relative_position),
                                 std::hash<u8>()(std::to_underlying(allele.type)),
                                 std::hash<u32>()(allele.length));
}

void ReadHomopolymerProfile::RecordBase(const u8 quality,
                                        const yc_decode::BaseType base_type,
                                        const AlignmentMetricsOptions& options) {
  is_del_only_coverage = false;
  is_discordant = is_discordant || base_type == yc_decode::BaseType::kDiscordant || quality == 0;
  is_low_quality = is_low_quality || quality < options.min_baseq || base_type < options.min_base_type;
}

void ReadHomopolymerProfile::RecordSubstitution(const u8 relative_position) {
  errors.emplace_back(HpAltAllele{.relative_position = relative_position, .type = AltType::kSubstitution, .length = 1});
}

void ReadHomopolymerProfile::RecordInsertion(const u8 relative_position,
                                             const std::string& sequence,
                                             const char hp_base) {
  const bool is_same_base_indel =
      !sequence.empty() && std::ranges::all_of(sequence, [hp_base](const char base) { return base == hp_base; });
  contains_heterogeneous_insertion = contains_heterogeneous_insertion || !is_same_base_indel;
  // Left align pure-repeat indels to avoid any ambiguity in their representation.
  errors.emplace_back(HpAltAllele{.relative_position = is_same_base_indel ? u8{0} : relative_position,
                                  .type = AltType::kInsertion,
                                  .length = static_cast<u32>(sequence.size())});
}

void ReadHomopolymerProfile::RecordDeletion(const u8 relative_position,
                                            const std::string& sequence,
                                            const char hp_base) {
  const bool is_same_base_indel =
      !sequence.empty() && std::ranges::all_of(sequence, [hp_base](const char base) { return base == hp_base; });
  // Left align pure-repeat indels to avoid any ambiguity in their representation.
  errors.emplace_back(HpAltAllele{.relative_position = is_same_base_indel ? u8{0} : relative_position,
                                  .type = AltType::kDeletion,
                                  .length = static_cast<u32>(sequence.size())});
}

}  // namespace xoos::alignment_metrics
