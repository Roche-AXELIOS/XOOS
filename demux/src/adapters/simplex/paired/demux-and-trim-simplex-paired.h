#pragma once

#include <limits>
#include <optional>

#include <gtl/phmap.hpp>

#include "adapters/simplex/demux-and-trim-simplex.h"

namespace xoos::demux {

/**
 * @class DemuxAndTrimSimplexPaired
 * @brief Demultiplexes normal YS reads whose 5' and 3' observations represent the same SID.
 *
 * Identifies barcode SIDs at both ends using LUT seed matching followed by DFA-based extension
 * through the adjacent fixed adapter regions. Each candidate receives an alignment-like
 * log-likelihood score, and concordant observations of the same SID jointly determine the insert
 * boundaries after both ends pass their own acceptance thresholds.
 *
 * Paired matching retains the best 5' candidate for every SID so a later 3' observation can form
 * a concordant pair even when that SID was not the globally best 5' candidate. A pair is evaluated
 * with independent 5'/3' evidence. A concordant pair is accepted only when each end clears its own
 * search-space-adjusted threshold; the two end scores are used only to rank otherwise valid pairs.
 */
class DemuxAndTrimSimplexPaired final : public DemuxAndTrimSimplex {
 public:
  /**
   * @brief Constructs the paired simplex demultiplexing and trimming engine.
   *
   * Initializes the shared SID matchers, fixed-region DFA classifiers, and anchor Bitap searchers.
   * Each SID end retains its own search-space model and acceptance threshold.
   *
   * @param param Runtime demultiplexing and trimming parameters, including score and read-length
   *   limits.
   * @param components Adapter components in molecule read order: anchor, SID, stem, stem, SID,
   *   anchor. Components are addressed by position in the shared simplex constructor.
   * @throws error::Error If the component layout or SID bounds are invalid, or if the minimum read
   *   length cannot reach an independent threshold.
   */
  DemuxAndTrimSimplexPaired(const DemuxAndTrimParam& param, const vec<AdapterComponent>& components);

  /**
   * @brief Finds the best concordant pair or falls back to the strongest accepted single end.
   *
   * Searches for 5' and 3' SID seeds, extends each seed through its flanking fixed regions, and
   * scores the resulting candidates by log likelihood. Same-SID candidates must clear both
   * independent end thresholds. If no concordant pair is accepted, the strongest accepted single
   * end determines the SID and the available trim boundary. Results are written to
   * `record.trim_info_simplex`.
   *
   * @param record Read record to demultiplex and trim; its simplex trim information is updated.
   * @return A const reference to the updated TrimInfoSimplex stored in @p record.
   */
  const TrimInfoSimplex& operator()(FixedReadRecord& record) const override;

 private:
  /**
   * @brief Best 5' candidate for each SID ID.
   *
   * Keeping one candidate per barcode is required because the globally best 5' candidate may not
   * be the SID observed at 3'. The table allows every valid 3' candidate to look up its concordant
   * 5' evidence directly.
   */
  using Candidates5p = gtl::flat_hash_map<u32, ScoredMatch>;

  /**
   * @brief Output of the 5' search stage.
   *
   * Contains the per-SID table needed by the pairing stage and the globally strongest 5' candidate
   * needed to compare paired evidence against the best singleton.
   */
  struct PairedSearch5pResult {
    /** @brief Highest-scoring valid 5' candidate for every SID ID. */
    Candidates5p candidates;
    /** @brief Highest-scoring valid 5' candidate across all SID IDs. */
    std::optional<ScoredMatch> best;
  };

  /**
   * @brief Output of the 3' search and pairing stage.
   *
   * The best unpaired 3' observation is retained for singleton reconstruction. The best pair
   * retains both observations so the caller can compare the pair against both singleton choices.
   */
  struct PairedSearch3pResult {
    /** @brief Highest-scoring 3' candidate that had no concordant 5' SID candidate. */
    std::optional<ScoredMatch> best_unpaired;
    /** @brief Highest-scoring valid 5' candidate from the selected concordant pair. */
    std::optional<ScoredMatch> best_pair_5p;
    /** @brief Highest-scoring valid 3' candidate from the selected concordant pair. */
    std::optional<ScoredMatch> best_pair_3p;
    /** @brief Highest combined score among pairs whose two ends independently pass. */
    s32 best_pair_score{std::numeric_limits<s32>::min()};
  };

  /**
   * @brief Searches the 5' side and collects the candidates needed for later pairing.
   *
   * Every SID keeps its highest-scoring valid candidate, while a second value tracks the strongest
   * 5' candidate across the entire pool for possible singleton reconstruction.
   *
   * @param record Read being processed.
   * @param bounds Read-level geometry and score thresholds prepared by the base class.
   * @param search_limit Exclusive upper coordinate for 5' SID seed discovery.
   * @return Per-SID 5' candidates and the globally strongest 5' candidate.
   */
  PairedSearch5pResult FindPaired5pCandidates(const FixedReadRecord& record,
                                              const SearchBounds& bounds,
                                              s32 search_limit) const;

  /**
   * @brief Searches the 3' region and pairs each candidate with the same SID retained at 5'.
   *
   * Each valid 3' candidate is looked up by barcode ID in the 5' candidate table. A concordant pair
   * must clear both independent thresholds and leave an ordered, nonempty insert. The strongest
   * pair is retained for comparison against the singleton candidates, while the strongest 3'
   * candidate is retained for singleton reconstruction.
   *
   * @param record Read being processed.
   * @param bounds Read-level geometry and score thresholds prepared by the base class.
   * @param search_limit Exclusive lower coordinate for 3' SID seed discovery.
   * @param candidates_5p Per-SID candidates produced by FindPaired5pCandidates.
   * @return The strongest singleton 3' candidate and the best accepted pair.
   */
  PairedSearch3pResult FindPaired3pCandidate(const FixedReadRecord& record,
                                             const SearchBounds& bounds,
                                             s32 search_limit,
                                             const Candidates5p& candidates_5p) const;

  /**
   * @brief Reconstructs a partial read when no concordant pair wins.
   *
   * Both singleton candidates are tested against their own independent threshold. Their per-end
   * SID, edit-distance, and score fields remain available in the result, and the stronger accepted
   * end supplies the sample SID and its corresponding insert boundary.
   *
   * @param bounds Read-level geometry used to compute the adjusted singleton threshold.
   * @param best_5p Strongest valid 5' candidate found during the first search stage.
   * @param best_3p Strongest valid 3' candidate without a concordant 5' partner.
   * @param result Output trim information populated with the accepted singleton evidence.
   */
  static void ReconstructPairedPartial(const SearchBounds& bounds,
                                       const std::optional<ScoredMatch>& best_5p,
                                       const std::optional<ScoredMatch>& best_3p,
                                       TrimInfoSimplex& result);
};

}  // namespace xoos::demux
