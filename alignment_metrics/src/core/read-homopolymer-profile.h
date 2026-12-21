#pragma once

#include <string>

#include <xoos/types/vec.h>
#include <xoos/yc-decode/yc-decoder.h>

#include "alignment-metrics-options.h"
#include "core/alt-allele.h"

namespace xoos::alignment_metrics {

constexpr char kHpStatUninitializedBase = '\0';

/**
 * A profile that describes a portion of a read that aligns to a homopolymer region on the reference.
 */
struct ReadHomopolymerProfile {
  // Whether the read spans the homopolymer region on the reference.
  bool is_spanning{false};
  // Whether the read only has deletion coverage in the reference homopolymer region.
  bool is_del_only_coverage{true};
  // Whether the read has discordant bases in the reference homopolymer region.
  bool is_discordant{false};
  // Whether the read has low-quality bases (below specified threshold) in the
  // reference homopolymer region.
  bool is_low_quality{false};
  // Whether the read contains an insertion of bases different from the reference homopolymer
  // base.
  bool contains_heterogeneous_insertion{false};
  // List of alternate alleles (errors) observed in the read for this reference homopolymer region.
  vec<HpAltAllele> errors;

  void RecordBase(u8 quality, yc_decode::BaseType base_type, const AlignmentMetricsOptions& options);
  void RecordSubstitution(u8 relative_position);
  void RecordInsertion(u8 relative_position, const std::string& sequence, char hp_base);
  void RecordDeletion(u8 relative_position, const std::string& sequence, char hp_base);
};

}  // namespace xoos::alignment_metrics
