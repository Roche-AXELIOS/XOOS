#pragma once

#include <cstddef>
#include <span>
#include <string>

#include <ankerl/unordered_dense.h>

#include <xoos/types/float.h>
#include <xoos/types/int.h>
#include <xoos/types/vec.h>

#include "core/alt-allele.h"
#include "core/error-counts.h"
#include "core/read-homopolymer-profile.h"
#include "metadata/alignment-metadata.h"
#include "metrics/metrics.h"
#include "metrics/stratified-metrics.h"

namespace xoos::alignment_metrics {

struct Pileup;
struct SuperRegion;

/**
 * A class to track depth information at a specific reference position.
 */
class DepthProfile {
 public:
  /**
   * Reset all depth counts to their initial state.
   */
  void Reset();

  /**
   * Public flag updated directly during pileup; indicates whether the position associated with this depth
   * profile should be considered for coverage calculations.
   */
  // NOLINTNEXTLINE(misc-non-private-member-variables-in-classes,cppcoreguidelines-non-private-member-variables-in-classes)
  bool has_coverage{false};
  /**
   * Adds depth information for a base aligned at this position.
   * @param is_concordant_duplex Whether the base is from a concordant duplex read.
   * @param passes_filters Whether the base passes quality and type filters.
   */
  void AddDepth(bool is_concordant_duplex, bool passes_filters);

  u32 GetDepth() const;

  u32 GetConcordantDuplexDepth() const;

  u32 GetFilteredDepth() const;

 private:
  u32 _depth{};
  u32 _concordant_duplex_depth{};
  u32 _filtered_depth{};
};

/**
 * A class to track error information at a specific reference position, including substitutions and indels.
 */
class ErrorProfile {
  CountsByErrorTypeAndReadProperty<u32> _total_errors{};
  vec<CountsByErrorTypeAndReadProperty<u32>> _errors_by_cluster_size;
  ankerl::unordered_dense::map<u16, CountsByReadProperty<u32>> _errors_by_substitution_type;
  ankerl::unordered_dense::map<AltAllele, u32, AltAlleleHash> _alt_counts;
  ankerl::unordered_dense::map<u8, MismatchCounts<u32>> _qscore_stats;
  u32 _inserted_bases{};
  u32 _deleted_bases{};

 public:
  /**
   * Reset all error counts and statistics to their initial state.
   */
  void Reset();

  /**
   * Add an aligned base to the error profile, updating total and cluster-specific stats.
   * @param alignment_metadata Metadata for the alignment containing the base.
   */
  void AddAlignedBase(const AlignmentMetadata& alignment_metadata);
  /**
   * Add a substitution error (reference mismatch) to the error profile, updating total and cluster-specific stats.
   * @param alt_base The observed base in the read.
   * @param ref_base The reference base.
   * @param alignment_metadata Metadata for the alignment containing the substitution.
   */
  void AddSubstitution(char alt_base, char ref_base, const AlignmentMetadata& alignment_metadata);
  /**
   * Add an insertion error to the error profile, updating total and cluster-specific stats.
   * @param ins_seq The inserted sequence.
   * @param alignment_metadata Metadata for the alignment containing the insertion.
   */
  void AddInsertion(const std::string& ins_seq, const AlignmentMetadata& alignment_metadata);
  /**
   * Add a deletion error to the error profile, updating total and cluster-specific stats.
   * @param del_seq The deleted sequence.
   * @param alignment_metadata Metadata for the alignment containing the deletion.
   */
  void AddDeletion(const std::string& del_seq, const AlignmentMetadata& alignment_metadata);
  /**
   * Add quality score data to the error profile.
   * @param qscore The quality score of the base.
   * @param is_mismatch Whether the base is a mismatch.
   * @param alignment_metadata Metadata for the alignment containing the base.
   */
  void AddQscoreData(u8 qscore, bool is_mismatch, const AlignmentMetadata& alignment_metadata);
  /**
   * Get the total depth (number of bases including indels) at this position.
   * @return The total depth.
   */
  u32 GetDepth() const;
  /**
   * Get the maximum alt (variant) allele fraction at the position associated with this error profile.
   */
  f64 GetMaxAltAlleleFraction() const;

  const CountsByErrorTypeAndReadProperty<u32>& GetTotalErrors() const;

  const vec<CountsByErrorTypeAndReadProperty<u32>>& GetErrorsByClusterSize() const;

  const ankerl::unordered_dense::map<u16, CountsByReadProperty<u32>>& GetErrorsBySubstitutionType() const;

  const ankerl::unordered_dense::map<u8, MismatchCounts<u32>>& GetQscoreStats() const;

  const ankerl::unordered_dense::map<AltAllele, u32, AltAlleleHash>& GetAltAlleleCounts() const;  // NOSONAR cpp:S5536

  u32 GetInsertedBases() const;

  u32 GetDeletedBases() const;
};

struct ReferenceContext {
  /**
   * The base character of the homopolymer (e.g., 'A', 'C', 'G', 'T').
   * This should be initialized when a `ReferenceContext` object is created
   * when homopolymer metrics are being tracked.
   */
  char hp_base{kHpStatUninitializedBase};
  /**
   * The length of the homopolymer.
   * This should be initialized when a `ReferenceContext` object is created
   * when homopolymer metrics are being tracked.
   */
  u8 hp_length{0};
  /**
   * Labels of regions that cover every position in this homopolymer.
   */
  u16 hp_labels{0};
  /**
   * The position of this profile within the homopolymer (0-indexed).
   */
  u8 relative_position_within_hp{0};
  /**
   * The GC content (as a percentage 0-100) of the window of size `gc_window_size`
   * starting at this position. If not applicable, this field is set to -1.
   */
  s8 window_gc_percentage{-1};
  /**
   * Reset all fields to their initial state.
   */
  void Reset();
};

/**
 * A class to track homopolymer error profiles at a specific reference position.
 * If a position is the first base of a homopolymer, an instance of this class is created to track errors
 * within the homopolymer region. For positions that are part of a homopolymer but not the first base, an instance
 * is still created but only the `relative_position_within_hp` field is set to allow back-referencing to the
 * first base of the homopolymer.
 */
struct HomopolymerProfile {
  /**
   * Reset all error counts and statistics to their initial state.
   */
  void Reset();
  /**
   * Add a read's homopolymer profile to this homopolymer profile.
   */
  void AddReadHomopolymerProfile(const ReadHomopolymerProfile& read_hp_profile, bool allow_heterogeneous_insertions);
  /**
   * Retrieve the homopolymer errors for an effective read with errors.
   * @param error_read_index The index among effective reads with errors.
   * @return A span of `HpAltAllele` representing the errors for the specified read.
   * @throws std::out_of_range if the index is invalid.
   */
  std::span<const HpAltAllele> GetHpErrorsForErrorRead(size_t error_read_index) const;

  /**
   * The number of reads that cover this homopolymer position.
   * This should be updated as reads are processed.
   */
  u32 total_reads{0};
  /**
   * The number of reads that span the entire homopolymer with sufficient anchor bases on both sides.
   * This should be updated as reads are processed.
   */
  u32 spanning_reads{0};
  /**
   * The number of spanning reads that cover the homopolymer region associated with this profile but have discordant
   * bases within the homopolymer. This should be updated when reads are processed.
   */
  u32 discordant_reads{0};
  /**
   * The number of spanning reads that cover the homopolymer region associated with this profile but have bases that do
   * not pass quality or type filters. This should be updated when reads are processed.
   */
  u32 low_quality_reads{0};
  /**
   * The number of spanning reads that cover the homopolymer region associated with this profile and have bases that
   * pass quality and type filters and do not have discordant bases within the homopolymer.
   */
  u32 effective_reads{0};
  /**
   * Start offsets in `effective_hp_errors` for effective reads with errors.
   * Effective reads without errors have no entry; the last read ends at `effective_hp_errors.size()`.
   */
  vec<u32> effective_hp_error_offsets_by_read;
  /**
   * The actual homopolymer errors observed for each effective read.
   * This is a flattened list of all errors across all effective reads
   * and can be used in conjunction with `effective_hp_error_offsets_by_read` to determine which errors belong to which
   * read.
   */
  vec<HpAltAllele> effective_hp_errors;
};

/**
 * Represents a pileup at a specific reference position, including depth, error, and homopolymer error profiles.
 */
struct Pileup {
  /**
   * Indicates whether this pileup position should be considered for metric calculations.
   * This should be initialized when a vector of `Pileup` objects is created for a genomic region, and
   * positions that are part of the region of interest should be marked as valid.
   */
  bool valid{false};
  /**
   * Indicates whether the position associated with this pileup is part of a homopolymer region.
   * This should be initialized when a vector of `Pileup` objects is created for a genomic region, and
   * positions that are part of homopolymers should be marked accordingly.
   * NOTE: Although homopolymer metrics are only collected at the first base of a homopolymer,
   * this flag is set for all bases within the homopolymer.
   */
  bool is_part_of_hp{false};
  /**
   * Additional information about the reference position associated with this pileup entry
   * such as information about the reference homopolymer that this position is a part of
   * and the GC content of the surrounding window.
   */
  ReferenceContext reference_context{};
  /**
   * The depth profile for this pileup position, tracking coverage information.
   */
  DepthProfile depth_profile;
  /**
   * The error profile for this pileup position, tracking substitution and indel error counts
   * and additional error statistics like error counts by cluster size and by substitution type.
   */
  ErrorProfile error_profile;
  /**
   * The homopolymer error and coverage count profile for this pileup position, if the position is the first base of a
   * homopolymer. For positions that are part of a homopolymer but not the first base, all fields except
   * `relative_position_within_hp` are left uninitialized. The `relative_position_within_hp` field is set so that it can
   * be used as a back-reference to the first base of the homopolymer when processing reads.
   */
  HomopolymerProfile hp_profile;
};

/**
 * Update the mean coverage histogram in the provided `Metrics` object based on the coverage data
 * from the given vector of `Pileup` objects and the associated `SuperRegion`. This histogram has
 * bins representing mean coverage levels and the values for each bin represent the number of
 * target regions (subregions) that fall within the corresponding mean coverage level.
 *
 * @param pileups The vector of `Pileup` objects containing coverage data.
 * @param super_region The `SuperRegion` object representing the genomic region associated with the pileups. Used to
 * identify target regions for histogram calculation.
 * @param metrics The `Metrics` object to update with mean coverage histogram data.
 */
void UpdateCoverageUniformityHistogram(const vec<Pileup>& pileups,
                                       const SuperRegion& super_region,
                                       StratifiedMetrics& metrics);

/**
 * Convenience overload that aggregates into a single (label-agnostic) Metrics container, ignoring
 * pileup/subregion label bit vectors. Intended for unit tests and non-stratified callers.
 */
void UpdateCoverageUniformityHistogram(const vec<Pileup>& pileups, const SuperRegion& super_region, Metrics& metrics);

/**
 * Aggregate metrics from a vector of pileups into the per-label containers of `metrics`. Each
 * subregion of `super_region` is routed into the label containers indicated by its `Interval.labels`
 * bit vector; a position covered by multiple labels contributes to each. In non-stratified mode the
 * single container receives every valid position.
 *
 * @param pileups The vector of `Pileup` objects to aggregate metrics from.
 * @param super_region The `SuperRegion` whose subregions carry the label routing information.
 * @param metrics The `StratifiedMetrics` object to update with aggregated data.
 * @param min_depth Minimum depth required to include a position in accuracy metrics aggregation.
 * @param max_alt_allele_fraction Maximum alt allele fraction allowed to include a position in base-level accuracy
 * metrics aggregation.
 * @param max_alt_allele_fraction_in_homopolymer Maximum alt allele fraction allowed to include an error in
 * homopolymer accuracy metrics aggregation.
 */
void AggregateMetricsFromPileups(const vec<Pileup>& pileups,
                                 const SuperRegion& super_region,
                                 StratifiedMetrics& metrics,
                                 u32 min_depth,
                                 f64 max_alt_allele_fraction,
                                 f64 max_alt_allele_fraction_in_homopolymer);

/**
 * Convenience overload that aggregates every valid pileup into a single (label-agnostic) Metrics
 * container. Intended for unit tests and non-stratified callers.
 */
void AggregateMetricsFromPileups(const vec<Pileup>& pileups,
                                 Metrics& metrics,
                                 u32 min_depth,
                                 f64 max_alt_allele_fraction,
                                 f64 max_alt_allele_fraction_in_homopolymer);

}  // namespace xoos::alignment_metrics
