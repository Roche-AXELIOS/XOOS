#include "core/pileup.h"

#include <algorithm>
#include <limits>
#include <span>
#include <string>

#include <xoos/error/error.h>
#include <xoos/types/int.h>
#include <xoos/util/math.h>

#include "core/error-counts.h"
#include "core/substitution-lookup.h"
#include "core/super-region.h"
#include "metadata/alignment-metadata.h"
#include "metrics/accuracy-metrics/hp-stat.h"
#include "metrics/metrics.h"

namespace xoos::alignment_metrics {

void DepthProfile::Reset() {
  _depth = 0;
  _concordant_duplex_depth = 0;
  _filtered_depth = 0;
  has_coverage = false;
}

void DepthProfile::AddDepth(const bool is_concordant_duplex, const bool passes_filters) {
  ++_depth;
  if (is_concordant_duplex) {
    ++_concordant_duplex_depth;
  }
  if (passes_filters) {
    ++_filtered_depth;
  }
}

u32 DepthProfile::GetDepth() const {
  return _depth;
}

u32 DepthProfile::GetConcordantDuplexDepth() const {
  return _concordant_duplex_depth;
}

u32 DepthProfile::GetFilteredDepth() const {
  return _filtered_depth;
}

void ErrorProfile::Reset() {
  _total_errors = CountsByErrorTypeAndReadProperty<u32>{};
  _errors_by_cluster_size.clear();
  _errors_by_substitution_type.clear();
  _alt_counts.clear();
  _qscore_stats.clear();
  _inserted_bases = 0;
  _deleted_bases = 0;
}

void ErrorProfile::AddAlignedBase(const AlignmentMetadata& alignment_metadata) {
  if (alignment_metadata.cluster_size > 0) {
    if (alignment_metadata.cluster_size >= _errors_by_cluster_size.size()) {
      _errors_by_cluster_size.resize(alignment_metadata.cluster_size + 1);
    }
    const size_t cluster_size_index = math::SatSub(alignment_metadata.cluster_size, u32{1});
    auto& cluster_stats = _errors_by_cluster_size[cluster_size_index];
    cluster_stats.totals.Add(alignment_metadata);
  }
  _total_errors.totals.Add(alignment_metadata);
}

void ErrorProfile::AddSubstitution(const char alt_base,
                                   const char ref_base,
                                   const AlignmentMetadata& alignment_metadata) {
  if (alignment_metadata.cluster_size > 0) {
    if (alignment_metadata.cluster_size >= _errors_by_cluster_size.size()) {
      _errors_by_cluster_size.resize(alignment_metadata.cluster_size + 1);
    }
    const size_t cluster_size_index = math::SatSub(alignment_metadata.cluster_size, u32{1});
    auto& cluster_stats = _errors_by_cluster_size[cluster_size_index];
    cluster_stats.substitutions.Add(alignment_metadata);
  }
  ++_alt_counts[{.type = AltType::kSubstitution, .sequence = std::string{alt_base}}];
  _total_errors.substitutions.Add(alignment_metadata);
  _errors_by_substitution_type[SubstitutionLookup::GetIndexForSubstitution(ref_base, alt_base)].Add(alignment_metadata);
}

void ErrorProfile::AddInsertion(const std::string& ins_seq, const AlignmentMetadata& alignment_metadata) {
  if (alignment_metadata.cluster_size > 0) {
    if (alignment_metadata.cluster_size >= _errors_by_cluster_size.size()) {
      _errors_by_cluster_size.resize(alignment_metadata.cluster_size + 1);
    }
    const size_t cluster_size_index = math::SatSub(alignment_metadata.cluster_size, u32{1});
    auto& cluster_stats = _errors_by_cluster_size[cluster_size_index];
    cluster_stats.insertions.Add(alignment_metadata);
  }
  ++_alt_counts[{.type = AltType::kInsertion, .sequence = ins_seq}];
  _total_errors.insertions.Add(alignment_metadata);
  _inserted_bases += static_cast<u32>(ins_seq.length());
}

void ErrorProfile::AddDeletion(const std::string& del_seq, const AlignmentMetadata& alignment_metadata) {
  if (alignment_metadata.cluster_size > 0) {
    if (alignment_metadata.cluster_size >= _errors_by_cluster_size.size()) {
      _errors_by_cluster_size.resize(alignment_metadata.cluster_size + 1);
    }
    const size_t cluster_size_index = math::SatSub(alignment_metadata.cluster_size, u32{1});
    auto& cluster_stats = _errors_by_cluster_size[cluster_size_index];
    cluster_stats.deletions.Add(alignment_metadata);
  }
  ++_alt_counts[{.type = AltType::kDeletion, .sequence = del_seq}];
  _total_errors.deletions.Add(alignment_metadata);
  _deleted_bases += static_cast<u32>(del_seq.length());
}

void ErrorProfile::AddQscoreData(u8 qscore, bool is_mismatch, const AlignmentMetadata& alignment_metadata) {
  _qscore_stats[qscore].Add(alignment_metadata, is_mismatch);
}

u32 ErrorProfile::GetDepth() const {
  CountsByErrorType<u32> stats;
  for (const auto& [alt_allele, alt_count] : _alt_counts) {
    const u32 count = alt_count;
    if (alt_allele.type == AltType::kInsertion) {
      stats.insertions += count;
    } else if (alt_allele.type == AltType::kDeletion) {
      stats.deletions += count;
    }
  }
  return stats.insertions + stats.deletions + _total_errors.totals.total;
}

f64 ErrorProfile::GetMaxAltAlleleFraction() const {
  const u32 depth = GetDepth();
  u32 max_alt_count = 0;
  for (const auto& [_, alt_count] : GetAltAlleleCounts()) {
    max_alt_count = std::max(max_alt_count, alt_count);
  }
  return depth > 0 ? static_cast<f64>(max_alt_count) / static_cast<f64>(depth) : 0.0;
}

const CountsByErrorTypeAndReadProperty<u32>& ErrorProfile::GetTotalErrors() const {
  return _total_errors;
}

const vec<CountsByErrorTypeAndReadProperty<u32>>& ErrorProfile::GetErrorsByClusterSize() const {
  return _errors_by_cluster_size;
}

const ankerl::unordered_dense::map<u16, CountsByReadProperty<u32>>& ErrorProfile::GetErrorsBySubstitutionType() const {
  return _errors_by_substitution_type;
}

const ankerl::unordered_dense::map<u8, MismatchCounts<u32>>& ErrorProfile::GetQscoreStats() const {
  return _qscore_stats;
}

const ankerl::unordered_dense::map<AltAllele, u32, AltAlleleHash>& ErrorProfile::GetAltAlleleCounts() const {
  return _alt_counts;
}

u32 ErrorProfile::GetInsertedBases() const {
  return _inserted_bases;
}

u32 ErrorProfile::GetDeletedBases() const {
  return _deleted_bases;
}

void HomopolymerProfile::Reset() {
  total_reads = 0;
  spanning_reads = 0;
  discordant_reads = 0;
  low_quality_reads = 0;
  effective_reads = 0;
  effective_hp_error_offsets_by_read.clear();
  effective_hp_errors.clear();
}

void HomopolymerProfile::AddReadHomopolymerProfile(const ReadHomopolymerProfile& read_hp_profile,
                                                   const bool allow_heterogeneous_insertions) {
  if (read_hp_profile.is_discordant) {
    ++discordant_reads;
  }
  if (read_hp_profile.is_low_quality || read_hp_profile.is_del_only_coverage) {
    ++low_quality_reads;
  }
  const bool pass_quality_filter =
      !read_hp_profile.is_low_quality && !read_hp_profile.is_del_only_coverage && !read_hp_profile.is_discordant;
  const bool is_effective = read_hp_profile.is_spanning && pass_quality_filter &&
                            (allow_heterogeneous_insertions || !read_hp_profile.contains_heterogeneous_insertion);
  if (is_effective) {
    if (!read_hp_profile.errors.empty()) {
      constexpr size_t kMaxHpErrors = std::numeric_limits<u32>::max();
      const size_t start = effective_hp_errors.size();
      if (start > kMaxHpErrors || read_hp_profile.errors.size() > kMaxHpErrors - start) {
        throw error::Error("Homopolymer error count exceeds maximum supported value of {}", kMaxHpErrors);
      }
      // Append the homopolymer error records from the current read to the list of effective homopolymer errors.
      effective_hp_errors.insert(
          effective_hp_errors.end(), read_hp_profile.errors.begin(), read_hp_profile.errors.end());
      // Record the starting offset of the current read's homopolymer error records in
      // the aggregate list of effective homopolymer errors so we know which errors belong to which read.
      effective_hp_error_offsets_by_read.emplace_back(static_cast<u32>(start));
    }
    ++effective_reads;
  }
}

std::span<const HpAltAllele> HomopolymerProfile::GetHpErrorsForErrorRead(const size_t error_read_index) const {
  const size_t start = effective_hp_error_offsets_by_read.at(error_read_index);
  const size_t end = error_read_index + 1 < effective_hp_error_offsets_by_read.size()
                         ? effective_hp_error_offsets_by_read.at(error_read_index + 1)
                         : effective_hp_errors.size();
  return std::span<const HpAltAllele>{effective_hp_errors}.subspan(start, end - start);
}

void ReferenceContext::Reset() {
  hp_base = kHpStatUninitializedBase;
  hp_length = 0;
  hp_labels = 0;
  relative_position_within_hp = 0;
  window_gc_percentage = -1;
}

namespace {

// Compute the mean-coverage histogram bin for a subregion from its per-position filtered depths.
u32 SubregionMeanCoverageBin(const vec<Pileup>& pileups, const SuperRegion& super_region, const Interval& region) {
  u64 total_aligned_bases = 0;
  const u64 region_length = ToUnsigned(region.end - region.start);
  for (s64 pos = region.start; pos < region.end; ++pos) {
    const auto pileup_index = static_cast<size_t>(pos - super_region.start);
    if (pileup_index < pileups.size() && pileups.at(pileup_index).valid) {
      total_aligned_bases += pileups.at(pileup_index).depth_profile.GetFilteredDepth();
    }
  }
  const f64 mean_coverage =
      region_length > 0 ? static_cast<f64>(total_aligned_bases) / static_cast<f64>(region_length) : 0.0;
  return static_cast<u32>(std::floor(mean_coverage));
}

// Record a subregion's mean-coverage bin into a single Metrics container's uniformity histogram.
void RecordMeanCoverageBin(Metrics& metrics, const u32 mean_coverage_bin) {
  if (metrics.coverage_metrics.has_value() && metrics.coverage_metrics->coverage_uniformity_metrics.has_value()) {
    ++metrics.coverage_metrics->coverage_uniformity_metrics->region_counts_by_mean_coverage[mean_coverage_bin];
  }
}

// Adds a valid pileup's depth into the coverage histograms.
void AggregateCoverage(const Pileup& pileup, Metrics& metrics) {
  if (pileup.depth_profile.has_coverage) {
    metrics.coverage_metrics->AddHistogramData(
        pileup.depth_profile.GetDepth(),
        pileup.depth_profile.GetConcordantDuplexDepth(),
        pileup.depth_profile.GetFilteredDepth(),
        pileup.is_part_of_hp && (pileup.reference_context.hp_labels & metrics.region_label) != 0);
  }
}

// Adds a valid pileup's error profile into the accuracy metrics, gated by depth and alt-allele-fraction thresholds.
void AggregateAccuracy(const Pileup& pileup, Metrics& metrics, const u32 min_depth, const f64 max_alt_allele_fraction) {
  auto& accuracy = metrics.accuracy_metrics.value();
  if (pileup.error_profile.GetDepth() < min_depth) {
    ++accuracy.base_level_accuracy_summary.positions_skipped_due_to_low_depth;
    ++accuracy.base_level_accuracy_summary.total_positions;
    return;
  }
  if (pileup.error_profile.GetMaxAltAlleleFraction() > max_alt_allele_fraction) {
    ++accuracy.base_level_accuracy_summary.positions_skipped_due_to_high_alt_allele_fraction;
    ++accuracy.base_level_accuracy_summary.total_positions;
    return;
  }
  accuracy.base_level_accuracy_summary += pileup.error_profile.GetTotalErrors();
  accuracy.base_level_accuracy_summary.inserted_bases += pileup.error_profile.GetInsertedBases();
  accuracy.base_level_accuracy_summary.deleted_bases += pileup.error_profile.GetDeletedBases();
  accuracy.errors_by_substitution_type += pileup.error_profile.GetErrorsBySubstitutionType();
  accuracy.qscore_stats += pileup.error_profile.GetQscoreStats();
  if (accuracy.errors_by_read_type.has_value()) {
    accuracy.errors_by_read_type.value() += pileup.error_profile.GetTotalErrors();
  }
  if (accuracy.errors_by_cluster_size.has_value()) {
    accuracy.errors_by_cluster_size.value() += pileup.error_profile.GetErrorsByClusterSize();
  }
  ++accuracy.base_level_accuracy_summary.total_positions;
}

struct ReadHpErrorPresence {
  bool has_substitution{false};
  bool has_insertion{false};
  bool has_deletion{false};
};

/**
 * Returns a vector indicating the presence of different types of homopolymer errors for each effective read with
 * errors. Each element in the returned vector corresponds to a read and contains flags indicating the presence of
 * substitution, insertion, and deletion errors in that read.
 */
vec<ReadHpErrorPresence> GetHpErrorPresenceByRead(const HomopolymerProfile& hp_profile,
                                                  const f64 max_alt_allele_fraction,
                                                  const u32 min_depth) {
  ankerl::unordered_dense::map<HpAltAllele, u32, HpAltAlleleHash> alt_counts;
  for (const auto& error : hp_profile.effective_hp_errors) {
    ++alt_counts[error];
  }

  // Create a vector to store the error types for each effective read with errors.
  vec<ReadHpErrorPresence> error_presence_by_read;
  error_presence_by_read.reserve(hp_profile.effective_hp_error_offsets_by_read.size());
  for (size_t error_read_index = 0; error_read_index < hp_profile.effective_hp_error_offsets_by_read.size();
       ++error_read_index) {
    ReadHpErrorPresence error_presence{};
    for (const auto& error : hp_profile.GetHpErrorsForErrorRead(error_read_index)) {
      // This read already has all three types of errors, so we can stop checking further errors for this read.
      if (error_presence.has_substitution && error_presence.has_insertion && error_presence.has_deletion) {
        break;
      }
      const u32 alt_count = alt_counts.at(error);
      const bool should_apply_af_filter = hp_profile.effective_reads >= min_depth && hp_profile.effective_reads > 0;
      const bool pass_af_filter =
          !should_apply_af_filter ||
          static_cast<f64>(alt_count) / static_cast<f64>(hp_profile.effective_reads) <= max_alt_allele_fraction;
      if (pass_af_filter) {
        switch (error.type) {
          using enum AltType;
          case kSubstitution:
            error_presence.has_substitution = true;
            break;
          case kInsertion:
            error_presence.has_insertion = true;
            break;
          case kDeletion:
            error_presence.has_deletion = true;
            break;
          default:
            break;
        }
      }
    }
    error_presence_by_read.emplace_back(error_presence);
  }
  return error_presence_by_read;
}

// Adds a valid homopolymer-anchor pileup's homopolymer error profile into the homopolymer accuracy stats.
void AggregateHomopolymerStats(const Pileup& pileup,
                               Metrics& metrics,
                               const u32 min_depth,
                               const f64 max_alt_allele_fraction) {
  if (!pileup.is_part_of_hp || (pileup.reference_context.hp_labels & metrics.region_label) == 0 ||
      pileup.reference_context.relative_position_within_hp != 0) {
    return;
  }
  auto& hp_metrics = metrics.accuracy_metrics->hp_stats->hp_stats[HpStatKey{
      .base = pileup.reference_context.hp_base, .hp_length = pileup.reference_context.hp_length}];
  hp_metrics.total_reads += pileup.hp_profile.total_reads;
  hp_metrics.spanning_reads += pileup.hp_profile.spanning_reads;
  hp_metrics.discordant_reads += pileup.hp_profile.discordant_reads;
  hp_metrics.low_quality_reads += pileup.hp_profile.low_quality_reads;
  hp_metrics.effective_reads += pileup.hp_profile.effective_reads;

  const vec<ReadHpErrorPresence> hp_error_presence_by_read =
      GetHpErrorPresenceByRead(pileup.hp_profile, max_alt_allele_fraction, min_depth);

  for (const ReadHpErrorPresence& error_presence : hp_error_presence_by_read) {
    if (error_presence.has_substitution) {
      ++hp_metrics.count_sub;
    }
    if (error_presence.has_insertion) {
      ++hp_metrics.count_ins;
    }
    if (error_presence.has_deletion) {
      ++hp_metrics.count_del;
    }
    if (error_presence.has_insertion || error_presence.has_deletion) {
      ++hp_metrics.count_indel;
    }
  }
}

// Aggregate a single valid pileup into one Metrics container.
void AggregatePileupInto(const vec<Pileup>& pileups,
                         const size_t pileup_index,
                         Metrics& target,
                         const u32 min_depth,
                         const f64 max_alt_allele_fraction,
                         const f64 max_alt_allele_fraction_in_homopolymer) {
  const auto& pileup = pileups.at(pileup_index);
  if (target.coverage_metrics.has_value()) {
    AggregateCoverage(pileup, target);
  }
  if (target.accuracy_metrics.has_value()) {
    AggregateAccuracy(pileup, target, min_depth, max_alt_allele_fraction);
    AggregateHomopolymerStats(pileup, target, min_depth, max_alt_allele_fraction_in_homopolymer);
  }
}

}  // namespace

void UpdateCoverageUniformityHistogram(const vec<Pileup>& pileups,
                                       const SuperRegion& super_region,
                                       StratifiedMetrics& metrics) {
  for (const auto& region : super_region.subregions) {
    const u32 mean_coverage_bin = SubregionMeanCoverageBin(pileups, super_region, region);
    // Route this subregion's mean-coverage bin into every label container it belongs to.
    metrics.ForEachContainer(
        region.labels, [mean_coverage_bin](Metrics& target) { RecordMeanCoverageBin(target, mean_coverage_bin); });
  }
}

void UpdateCoverageUniformityHistogram(const vec<Pileup>& pileups, const SuperRegion& super_region, Metrics& metrics) {
  for (const auto& region : super_region.subregions) {
    RecordMeanCoverageBin(metrics, SubregionMeanCoverageBin(pileups, super_region, region));
  }
}

void AggregateMetricsFromPileups(const vec<Pileup>& pileups,
                                 const SuperRegion& super_region,
                                 StratifiedMetrics& metrics,
                                 const u32 min_depth,
                                 const f64 max_alt_allele_fraction,
                                 const f64 max_alt_allele_fraction_in_homopolymer) {
  // Subregions are disjoint (enforced by CreateSuperRegion), so iterating their positions visits
  // each valid pileup at most once. Routing per subregion lets us read the label bit vector from the
  // subregion's Interval instead of storing it on every pileup position.
  for (const auto& subregion : super_region.subregions) {
    auto aggregate_subregion = [&subregion,  // NOSONAR cpp:S1188
                                &super_region,
                                &pileups,
                                min_depth,
                                max_alt_allele_fraction,
                                max_alt_allele_fraction_in_homopolymer](Metrics& target) {
      for (s64 pos = subregion.start; pos < subregion.end; ++pos) {
        const auto pileup_index = static_cast<size_t>(pos - super_region.start);
        if (pileup_index >= pileups.size()) {
          continue;
        }
        const auto& pileup = pileups.at(pileup_index);
        if (pileup.valid) {
          AggregatePileupInto(pileups,
                              pileup_index,
                              target,
                              min_depth,
                              max_alt_allele_fraction,
                              max_alt_allele_fraction_in_homopolymer);
        }
      }
    };
    metrics.ForEachContainer(subregion.labels, aggregate_subregion);
  }
}

void AggregateMetricsFromPileups(const vec<Pileup>& pileups,
                                 Metrics& metrics,
                                 const u32 min_depth,
                                 const f64 max_alt_allele_fraction,
                                 const f64 max_alt_allele_fraction_in_homopolymer) {
  for (size_t pileup_index = 0; pileup_index < pileups.size(); ++pileup_index) {
    if (!pileups.at(pileup_index).valid) {
      continue;
    }
    AggregatePileupInto(
        pileups, pileup_index, metrics, min_depth, max_alt_allele_fraction, max_alt_allele_fraction_in_homopolymer);
  }
}

}  // namespace xoos::alignment_metrics
