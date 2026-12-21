#include "util/homopolymer-util.h"

#include <limits>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include <htslib/sam.h>

#include <xoos/error/error.h>
#include <xoos/io/htslib-util/htslib-ptr.h>
#include <xoos/types/int.h>
#include <xoos/util/sequence-functions.h>
#include <xoos/yc-decode/yc-decoder.h>

#include "alignment-metrics-options.h"
#include "core/super-region.h"

namespace xoos::alignment_metrics {

constexpr s32 kNBaseInt = 15;

Homopolymers FindHomopolymers(const std::string_view sequence, const u16 min_hp_length, const u16 max_hp_length) {
  Homopolymers homopolymers;
  u64 hp_start = 0;
  while (hp_start < sequence.size()) {
    const char hp_base = sequence.at(hp_start);
    u64 next_pos = sequence.find_first_not_of(hp_base, hp_start);
    if (next_pos == std::string_view::npos) {
      next_pos = sequence.size();
    }
    const u64 hp_end = next_pos - 1;
    const u64 hp_length = hp_end - hp_start + 1;
    if (sequence::IsACGT(hp_base) && hp_length >= min_hp_length && hp_length <= max_hp_length) {
      homopolymers.emplace_back(hp_start, hp_end, hp_base);
    }
    hp_start = next_pos;
  }
  return homopolymers;
}

Homopolymers FindHomopolymers(const std::string_view sequence) {
  return FindHomopolymers(sequence, kHpMinLength, std::numeric_limits<u16>::max());
}

Homopolymers FindHomopolymersAndIncludeBoundaryBases(const std::string_view sequence) {
  if (sequence.empty()) {
    return {};
  }
  Homopolymers homopolymers = FindHomopolymers(sequence);
  const u64 initial_position = 0;
  const u64 terminal_position = sequence.size() - 1;
  if (sequence::IsACGT(sequence.at(initial_position)) &&
      (homopolymers.empty() || std::get<0>(homopolymers.front()) != initial_position)) {
    // Add the initial base of the subregion in case it is the continuation of a homopolymer from the previous
    // subregion.
    homopolymers.emplace(homopolymers.begin(), initial_position, initial_position, sequence.at(initial_position));
  }
  if (sequence::IsACGT(sequence.at(terminal_position)) && terminal_position != initial_position &&
      (homopolymers.empty() || std::get<1>(homopolymers.back()) != terminal_position)) {
    // Add the terminal base of the subregion in case it is the start of an HP
    // that continues into the next subregion across the boundary.
    homopolymers.emplace_back(terminal_position, terminal_position, sequence.at(terminal_position));
  }
  return homopolymers;
}

std::vector<ReferenceHomopolymer> FindReferenceHomopolymers(const std::string_view sequence,
                                                            const u16 min_hp_length,
                                                            const u16 max_hp_length,
                                                            const SuperRegion& region) {
  std::vector<ReferenceHomopolymer> homopolymers;
  constexpr char kHpBaseUninitialized = '\0';

  // Keep track of the start position, end position, base
  // and labels of the most recently encountered homopolymer
  // so we can determine if a new homopolymer is the continuation
  // of the previous one.
  u64 pending_hp_start = 0;
  u64 pending_hp_end = 0;
  char pending_hp_base = kHpBaseUninitialized;
  u16 pending_hp_labels = 0;

  const u64 region_start = ToUnsigned(region.start);
  const u64 region_end = ToUnsigned(region.end);

  // Lambda to add the pending homopolymer if it meets the criteria.
  const auto add_pending_homopolymer = [&]() {
    // We do not consider homopolymers that starts or ends at a position
    // not covered by any subregion.
    const bool starts_outside_subregion = pending_hp_start == region_start
                                              ? region.start_position_truncates_hp
                                              : sequence.at(pending_hp_start - region_start - 1) == pending_hp_base;
    const bool ends_outside_subregion = pending_hp_end + 1 == region_end
                                            ? region.end_position_truncates_hp
                                            : sequence.at(pending_hp_end - region_start + 1) == pending_hp_base;
    const u64 pending_hp_length = pending_hp_end - pending_hp_start + 1;
    const bool is_valid_length = pending_hp_length >= min_hp_length && pending_hp_length <= max_hp_length;
    if (pending_hp_labels != 0 && !starts_outside_subregion && !ends_outside_subregion && is_valid_length) {
      homopolymers.emplace_back(pending_hp_start, pending_hp_end, pending_hp_base, pending_hp_labels);
    }
  };

  for (const auto& subregion : region.subregions) {
    const auto subregion_sequence =
        sequence.substr(ToUnsigned(subregion.start - region.start), ToUnsigned(subregion.end - subregion.start));
    auto subregion_homopolymers = FindHomopolymersAndIncludeBoundaryBases(subregion_sequence);
    for (const auto& [hp_start, hp_end, hp_base] : subregion_homopolymers) {
      const u64 hp_start_abs = ToUnsigned(subregion.start) + hp_start;
      const u64 hp_end_abs = ToUnsigned(subregion.start) + hp_end;
      if (pending_hp_base != kHpBaseUninitialized && hp_start_abs == pending_hp_end + 1 && hp_base == pending_hp_base) {
        // The current homopolymer is a continuation of the pending homopolymer
        // extend the end position of the pending homopolymer.
        pending_hp_end = hp_end_abs;
        // Update the pending homopolymer labels with the intersection
        // of the current subregion labels.
        pending_hp_labels &= subregion.labels;
        continue;
      }
      // We either have no pending homopolymer or the current homopolymer is no longer
      // a continuation of the pending one (either the bases don't match or there is a gap).
      if (pending_hp_base != kHpBaseUninitialized) {
        add_pending_homopolymer();
      }
      pending_hp_start = hp_start_abs;
      pending_hp_end = hp_end_abs;
      pending_hp_base = hp_base;
      pending_hp_labels = subregion.labels;
    }
  }
  if (pending_hp_base != kHpBaseUninitialized) {
    add_pending_homopolymer();
  }
  return homopolymers;
}

Homopolymers FindReadHomopolymers(const bam1_t* bam1_ptr, u16 min_hp_length, std::optional<u16> max_hp_length) {
  Homopolymers homopolymers;
  u64 hp_start = 0;
  u64 hp_end = 0;
  const u64 alignment_end = bam1_ptr->core.l_qseq;
  const u8* seq = bam_get_seq(bam1_ptr);
  // start at position 1
  for (u64 i = 1; i < alignment_end;) {
    // if we find a beginning of a homopolymer, then we need to find the end of it
    const auto base0 = bam_seqi(seq, i);
    // exclude 'N' bases
    if (base0 == bam_seqi(seq, i - 1) && base0 != kNBaseInt) {
      // Current base is the same as the previous one; extend the end position of the homopolymer
      const auto current_base = base0;
      while (bam_seqi(seq, i) == current_base && i < alignment_end) {
        hp_end = i;
        ++i;
      }
      // both are inclusive, so we need to subtract 1
      // if max_hp_length is not set, then we don't need to check the length
      // otherwise we need to check if the length is less than or equal to the max_hp_length
      if (hp_end - hp_start + 1 >= min_hp_length &&
          (!max_hp_length.has_value() || hp_end - hp_start + 1 <= max_hp_length.value())) {
        homopolymers.emplace_back(hp_start, hp_end, seq_nt16_str[current_base]);
      }
    } else {
      hp_start = i;
      hp_end = i;
      ++i;
    }
  }
  return homopolymers;
}

void ModifyBaseQualityForHomopolymers(ReadQualities& read_qualities,
                                      const Homopolymers& homopolymers,
                                      const u8 base_quality_threshold_for_hp_masking) {
  for (const auto& [start, end, _] : homopolymers) {
    // Find the minimum quality in the homopolymer region
    const u8 min_quality = *std::min_element(read_qualities.qualities.begin() + ToSigned(start),
                                             read_qualities.qualities.begin() + ToSigned(end) + 1);
    if (min_quality <= base_quality_threshold_for_hp_masking && start <= end &&
        end < read_qualities.modified_qualities.size()) {
      std::fill(read_qualities.modified_qualities.begin() + ToSigned(start),
                read_qualities.modified_qualities.begin() + ToSigned(end) + 1,
                min_quality);
    }
  }
}

void ModifyBaseTypeForHomopolymers(ReadQualities& read_qualities, const Homopolymers& homopolymers) {
  for (const auto& [start, end, _] : homopolymers) {
    const yc_decode::BaseType min_base_type = *std::min_element(read_qualities.base_types.begin() + ToSigned(start),
                                                                read_qualities.base_types.begin() + ToSigned(end) + 1);
    if (min_base_type == yc_decode::BaseType::kDiscordant && start <= end &&
        end < read_qualities.modified_base_types.size()) {
      std::fill(read_qualities.modified_base_types.begin() + ToSigned(start),
                read_qualities.modified_base_types.begin() + ToSigned(end) + 1,
                min_base_type);
    }
  }
}

namespace {
ReadQualities CreateMappedQualities(const bam1_t* bam, bool disable_base_type_decoding) {
  ReadQualities read_qualities;
  // Create a vector of modified qualities and unadjusted qualities
  std::vector<u8> unadjusted_qualities(bam->core.l_qseq, 0);

  // Get the unadjusted qualities from the BAM record
  const u8* unadjusted_qual = bam_get_qual(bam);
  for (u32 i = 0; std::cmp_less(i, bam->core.l_qseq); i++) {
    // unadjusted_qual is a raw C array returned by htslib, indexed within its l_qseq bounds.
    // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-pointer-arithmetic)
    unadjusted_qualities[i] = unadjusted_qual[i];
  }

  // If the read is duplex, we need to adjust the base type for bases.
  // We don't know if the bam record is duplex so we explicitly deconstruct the YC tag and if empty, we assume simplex.
  std::vector<yc_decode::BaseType> base_types(unadjusted_qualities.size(), yc_decode::BaseType::kSimplex);
  if (!disable_base_type_decoding) {
    try {
      const auto yc_tag = yc_decode::DeserializeYcTag(bam);
      base_types = yc_tag.GetBaseTypes();
    } catch (const std::runtime_error& e) {
      throw error::Error(
          "{}. "
          "To bypass YC tag deserialization, set the flag `--skip-base-type-decoding`.",
          e.what());
    }
    // If no base types were decoded, we assume simplex
    if (base_types.empty()) {
      base_types.resize(unadjusted_qualities.size(), yc_decode::BaseType::kSimplex);
    }
    // If some base types were decoded but the length doesn't match the read length, we throw an error
    // because it indicates a malformed YC tag
    try {
      yc_decode::RequireConsistentReadLength(bam, base_types);
    } catch (const std::runtime_error& e) {
      throw error::Error(
          "{}. "
          "To bypass YC tag deserialization, set the flag `--skip-base-type-decoding`.",
          e.what());
    }
  }
  read_qualities.base_types = base_types;
  read_qualities.modified_base_types = base_types;
  read_qualities.qualities = std::move(unadjusted_qualities);
  read_qualities.modified_qualities = read_qualities.qualities;
  return read_qualities;
}
}  // namespace

ReadQualities MaskReadHomopolymers(const bam1_t* bam_ptr,
                                   const bool disable_hp_masking,
                                   const bool disable_base_type_decoding,
                                   const u8 base_quality_threshold_for_hp_masking) {
  auto read_qualities = CreateMappedQualities(bam_ptr, disable_base_type_decoding);
  if (disable_hp_masking) {
    return read_qualities;
  }
  // Make a pass through the sequence to find all homopolymer positions
  // We do not specify a max_hp_length here because we want to find all homopolymers
  // for the purpose of quality modification
  const Homopolymers homopolymers = FindReadHomopolymers(bam_ptr, kHpMinLength);
  if (!homopolymers.empty()) {
    // Only modify base quality if there is no base type information (i.e. no YC tag)
    // This is to avoid removing additional HPs with calibrated base qualities
    if (bam_aux_get(bam_ptr, "YC") == nullptr || disable_base_type_decoding) {
      ModifyBaseQualityForHomopolymers(read_qualities, homopolymers, base_quality_threshold_for_hp_masking);
    } else {
      ModifyBaseTypeForHomopolymers(read_qualities, homopolymers);
    }
  }
  return read_qualities;
}

}  // namespace xoos::alignment_metrics
