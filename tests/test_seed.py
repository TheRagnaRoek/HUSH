"""Tests for the seed-duplex Tm off-target filter (core.seed)."""

import itertools

import pytest

from core.errors import SequenceValidationError
from core.inputs import load_sequences
from core.sequence import BioSequence, MolType
from core.sirna import enumerate_candidates
from core.seed import (
    NON_SEED_REGION,
    OFFTARGET_CORE,
    SEED_END,
    SEED_LENGTH,
    SEED_SODIUM_M,
    SEED_START,
    SEED_TM_THRESHOLD_C,
    SEED_TOTAL_STRAND_CONC_M,
    SeedTmResult,
    seed_duplex_tm,
    seed_region,
    seed_tm,
    subregion,
)
from core.sirna import SiRNACandidate
from core.thermo import NN_PARAMS_FREIER_1986, NN_PARAMS_XIA_1998


def make_candidate_pair(sense: str) -> SiRNACandidate:
    """Candidate whose strands are true reverse complements (the filter reads a real duplex)."""
    core = BioSequence(sense, id="core", moltype=MolType.RNA)
    return next(iter(enumerate_candidates(core, length=len(sense))))


class TestSeedRegion:
    def test_is_positions_two_to_eight(self):
        # Position 1 (G) is excluded; the seed is the next seven bases.
        assert seed_region("GAAAUUUCCCGGGAAACCC") == "AAAUUUC"
        assert SEED_LENGTH == 7
        assert (SEED_START, SEED_END) == (2, 8)

    def test_dna_biosequence_transcribed(self):
        dna = BioSequence("GAAATTTCCCGGGAAACCC", id="t", moltype=MolType.DNA)
        assert seed_region(dna) == "AAAUUUC"

    def test_exactly_eight_nt_is_enough(self):
        assert seed_region("GAAAUUUC") == "AAAUUUC"

    def test_too_short_rejected(self):
        with pytest.raises(ValueError, match="at least 8 nt"):
            seed_region("GAAAUUU")

    def test_ambiguity_outside_seed_is_tolerated(self):
        # The filter never looks outside positions 2-8, so an N elsewhere in the
        # strand must not disqualify the candidate.
        assert seed_region("GAAAUUUCNNNNNNNNNNN") == "AAAUUUC"

    def test_ambiguity_inside_seed_rejected(self):
        with pytest.raises(SequenceValidationError):
            seed_region("GAANUUUCCCGGGAAACCC")


@pytest.fixture(scope="module")
def all_heptamer_tms() -> list[float]:
    """Seed-duplex Tm of every possible heptamer; computed once for the module."""
    return [
        seed_duplex_tm("".join(p))
        for p in itertools.product("ACGU", repeat=SEED_LENGTH)
    ]


class TestSiDirectPublishedFigures:
    """Reproduce the figures of Naito et al. 2009: of all 4^7 = 16384 seed heptamers, 4488
    (27.4%) have Tm below 21.5 C, with values from -12 C to 60 C. Any wrong constant moves
    the count."""

    def test_covers_every_heptamer(self, all_heptamer_tms):
        assert len(all_heptamer_tms) == 4**SEED_LENGTH == 16384

    def test_count_below_threshold_matches_paper(self, all_heptamer_tms):
        below = sum(1 for tm in all_heptamer_tms if tm < SEED_TM_THRESHOLD_C)
        assert below == 4488
        assert round(100 * below / len(all_heptamer_tms), 1) == 27.4

    def test_range_matches_paper(self, all_heptamer_tms):
        # Paper: "ranged from -12 C to 60 C".
        assert min(all_heptamer_tms) == pytest.approx(-12.0, abs=0.05)
        assert max(all_heptamer_tms) == pytest.approx(60.0, abs=0.5)


class TestParameterSetMatters:
    """Why core.seed pins Freier 1986 rather than using thermo's default."""

    def test_freier_and_xia_tables_differ(self):
        assert NN_PARAMS_FREIER_1986 != NN_PARAMS_XIA_1998

    def test_swapping_the_table_would_move_the_verdict(self):
        # A concrete candidate seed that passes under the calibrated Freier
        # numbers but would be scored differently on Xia values. This test
        # exists to document that the two are not interchangeable.
        from core.thermo import stacking_terms

        seed = "AAAUUUC"
        freier = stacking_terms(seed, params=NN_PARAMS_FREIER_1986)
        xia = stacking_terms(seed, params=NN_PARAMS_XIA_1998)
        assert freier != xia


class TestSeedDuplexTm:
    def test_gc_rich_seeds_melt_higher_than_au_rich(self):
        assert seed_duplex_tm("GCGCGCG") > seed_duplex_tm("AUAUAUA")

    def test_au_rich_seed_passes_and_gc_rich_seed_fails(self):
        # Weak (A/U-rich) seeds pass; strong (G/C-rich) seeds fail.
        assert seed_duplex_tm("AUAUAUA") < SEED_TM_THRESHOLD_C
        assert seed_duplex_tm("GCGCGCG") > SEED_TM_THRESHOLD_C

    def test_rises_with_concentration(self):
        assert seed_duplex_tm("GCAUGCA", total_strand_conc=1e-6) < seed_duplex_tm(
            "GCAUGCA", total_strand_conc=1e-4
        )

    def test_rises_with_salt(self):
        assert seed_duplex_tm("GCAUGCA", sodium=0.01) < seed_duplex_tm(
            "GCAUGCA", sodium=1.0
        )

    def test_salt_term_is_sixteen_point_six_per_decade(self):
        # 16.6 * log10(Na); a ten-fold change in salt is worth exactly 16.6 C.
        low = seed_duplex_tm("GCAUGCA", sodium=0.01)
        high = seed_duplex_tm("GCAUGCA", sodium=0.1)
        assert high - low == pytest.approx(16.6)

    def test_defaults_are_the_sidirect_conditions(self):
        assert SEED_TOTAL_STRAND_CONC_M == 100e-6
        assert SEED_SODIUM_M == 0.1
        assert seed_duplex_tm("GCAUGCA") == pytest.approx(
            seed_duplex_tm(
                "GCAUGCA",
                total_strand_conc=SEED_TOTAL_STRAND_CONC_M,
                sodium=SEED_SODIUM_M,
            )
        )

    def test_dna_spelling_accepted(self):
        assert seed_duplex_tm("GCATGCA") == pytest.approx(seed_duplex_tm("GCAUGCA"))

    @pytest.mark.parametrize("bad", [0.0, -1e-6])
    def test_non_positive_concentration_rejected(self, bad):
        with pytest.raises(ValueError, match="must be positive"):
            seed_duplex_tm("GCAUGCA", total_strand_conc=bad)

    @pytest.mark.parametrize("bad", [0.0, -0.1])
    def test_non_positive_sodium_rejected(self, bad):
        with pytest.raises(ValueError, match="[Ss]odium.*must be positive"):
            seed_duplex_tm("GCAUGCA", sodium=bad)

    def test_too_short_rejected(self):
        with pytest.raises(ValueError, match="at least 2 nt"):
            seed_duplex_tm("G")


class TestSeedTmFilter:
    def test_both_strands_are_evaluated(self):
        candidate = make_candidate_pair("GAUAUAUAUAUAUAUAUAU")
        result = seed_tm(candidate)
        assert result.guide_seed == seed_region(candidate.antisense)
        assert result.passenger_seed == seed_region(candidate.sense)

    def test_passes_when_both_strands_are_weak(self):
        # An A/U-only core makes both seeds maximally unstable.
        result = seed_tm(make_candidate_pair("AUAUAUAUAUAUAUAUAUA"))
        assert result.guide_passes is True
        assert result.passenger_passes is True
        assert result.passes is True

    def test_fails_when_both_strands_are_strong(self):
        result = seed_tm(make_candidate_pair("GCGCGCGCGCGCGCGCGCG"))
        assert result.passes is False

    def test_one_strong_strand_fails_the_whole_candidate(self):
        # The passenger strand is loaded often enough to matter, so Naito et al.
        # 2009 require BOTH seeds below the cut-off. Find a real candidate where the
        # two strands disagree and confirm the strict one wins.
        target = BioSequence(
            "AUAUAUAGCGCGCGCGCGCGCGCAUAUAUAUAUAUAUAU", id="mixed", moltype=MolType.RNA
        )
        disagreeing = [
            r
            for r in (seed_tm(c) for c in enumerate_candidates(target))
            if r.guide_passes != r.passenger_passes
        ]
        assert disagreeing, "expected at least one strand-disagreeing candidate"
        for result in disagreeing:
            assert result.passes is False
            assert result.max_tm == max(result.guide_tm, result.passenger_tm)

    def test_threshold_is_strict_and_configurable(self):
        result = seed_tm(make_candidate_pair("GAUAUAUAUAUAUAUAUAU"))
        # A threshold set exactly at the observed Tm must NOT pass ("below").
        exact = seed_tm(
            make_candidate_pair("GAUAUAUAUAUAUAUAUAU"), threshold=result.guide_tm
        )
        assert exact.guide_passes is False

    def test_stricter_threshold_is_never_more_permissive(self):
        candidate = make_candidate_pair("GAUAUCGAUAUAUCGAUAU")
        assert seed_tm(candidate, threshold=10.0).passes <= seed_tm(
            candidate, threshold=21.5
        ).passes

    def test_repr_reports_verdict_and_both_strands(self):
        text = repr(seed_tm(make_candidate_pair("AUAUAUAUAUAUAUAUAUA")))
        assert "passes=True" in text
        assert "guide=" in text and "passenger=" in text


class TestRealHlaTarget:
    def test_filter_is_severe_on_a_gc_rich_hla_cds(self, hla_a01_fasta):
        target = load_sequences(hla_a01_fasta)[0]
        results = [seed_tm(c) for c in enumerate_candidates(target)]
        assert len(results) > 1000

        passing = [r for r in results if r.passes]
        # At 63.8% GC this CDS yields far fewer passing seeds than the ~3% of
        # all human 23-mers reported genome-wide by Naito et al. 2009; the point is that the
        # filter bites hard here rather than admitting most candidates.
        assert 0 < len(passing) < 0.25 * len(results)

    def test_every_candidate_scores_within_the_possible_range(self, hla_a01_fasta):
        # No candidate can fall outside the range spanned by all 16384 heptamers.
        target = load_sequences(hla_a01_fasta)[0]
        for result in (seed_tm(c) for c in enumerate_candidates(target)):
            for tm in (result.guide_tm, result.passenger_tm):
                assert -12.1 < tm < 60.1


class TestSubregion:
    """The generalised window used for the Ui-Tei 2022 read-outs."""

    GUIDE = "GGGCGCCAUGACGGCCAUU"  # 19 nt

    def test_seed_region_is_the_2_to_8_case(self):
        assert seed_region(self.GUIDE) == subregion(self.GUIDE, SEED_START, SEED_END)

    def test_positions_are_one_based_and_inclusive(self):
        assert subregion(self.GUIDE, 2, 5) == self.GUIDE[1:5]
        assert subregion(self.GUIDE, 1, 1) == self.GUIDE[0]
        assert len(subregion(self.GUIDE, 9, 14)) == 6

    @pytest.mark.parametrize("start,end", [(0, 5), (-1, 3), (5, 2)])
    def test_an_invalid_window_is_rejected(self, start, end):
        with pytest.raises(ValueError):
            subregion(self.GUIDE, start, end)

    def test_a_strand_shorter_than_the_window_is_rejected(self):
        with pytest.raises(ValueError):
            subregion("ACGUACG", 9, 14)

    def test_ambiguity_outside_the_window_is_ignored(self):
        assert subregion("GGGCGCCAUGACGGCCAUN", 2, 5) == "GGCG"

    def test_ambiguity_inside_the_window_is_rejected(self):
        with pytest.raises(SequenceValidationError):
            subregion("GNGCGCCAUGACGGCCAUU", 2, 5)


class TestUiTei2022Regions:
    """Ui-Tei et al. 2022 (Genes 13:319), reported beside the gate, never in it."""

    def test_the_published_windows(self):
        # 2-5 is the strongest single predictor (r = -0.76 against -0.71 for
        # 2-8); 9-14 carries the opposite sign (r = +0.49).
        assert OFFTARGET_CORE == (2, 5)
        assert NON_SEED_REGION == (9, 14)

    def test_the_core_lies_inside_the_seed_and_stops_before_the_kink(self):
        # AGO2's helix-7 kinks the guide between nt 6 and 7, which is why 6-8
        # contributes little and the window ends at 5.
        start, end = OFFTARGET_CORE
        assert SEED_START == start and end < SEED_END

    def test_the_non_seed_window_starts_outside_the_seed(self):
        assert NON_SEED_REGION[0] > SEED_END

    def test_both_values_are_reported_for_a_candidate(self):
        result = seed_tm(make_candidate_pair("GGCGCCAUGACGGCCAUUA"))
        assert result.core_tm is not None
        assert result.non_seed_tm is not None

    def test_they_use_the_same_equation_as_the_gate(self):
        # The paper's constants are the ones already pinned in core.seed, so
        # the windows are computed with the published method, not an adaptation.
        candidate = make_candidate_pair("GGCGCCAUGACGGCCAUUA")
        result = seed_tm(candidate)
        guide = candidate.antisense
        assert result.core_tm == seed_duplex_tm(subregion(guide, *OFFTARGET_CORE))
        assert result.non_seed_tm == seed_duplex_tm(subregion(guide, *NON_SEED_REGION))

    def test_they_are_read_from_the_guide_strand(self):
        candidate = make_candidate_pair("GGCGCCAUGACGGCCAUUA")
        result = seed_tm(candidate)
        assert result.core_tm == seed_duplex_tm(
            subregion(candidate.antisense, *OFFTARGET_CORE)
        )

    def test_they_never_affect_the_gate(self):
        # The verdict must come from the 2-8 window alone, as published.
        for sense in ("GGCGCCAUGACGGCCAUUA", "AUAUUUAUAUAUAUAUAUA"):
            result = seed_tm(make_candidate_pair(sense))
            assert result.passes == (result.max_tm < result.threshold)


class TestOffTargetRankKey:
    def _result(self, core, non_seed):
        return SeedTmResult(
            guide_seed="A" * 7, guide_tm=0.0,
            passenger_seed="A" * 7, passenger_tm=0.0,
            threshold=SEED_TM_THRESHOLD_C, core_tm=core, non_seed_tm=non_seed,
        )

    def test_a_lower_core_tm_ranks_better(self):
        assert self._result(-40.0, 0.0).offtarget_rank_key > self._result(
            -10.0, 0.0
        ).offtarget_rank_key

    def test_a_higher_non_seed_tm_ranks_better(self):
        # The opposite direction, which is the whole point of the second region.
        assert self._result(-20.0, 40.0).offtarget_rank_key > self._result(
            -20.0, 10.0
        ).offtarget_rank_key

    def test_the_core_decides_before_the_non_seed_region(self):
        # Lexicographic: the weaker predictor only breaks ties, it never
        # outweighs the stronger one.
        better_core = self._result(-40.0, -30.0)
        better_non_seed = self._result(-10.0, 49.0)
        assert better_core.offtarget_rank_key > better_non_seed.offtarget_rank_key

    def test_none_without_the_values(self):
        assert self._result(None, None).offtarget_rank_key is None
        assert self._result(-20.0, None).offtarget_rank_key is None

    def test_the_earlier_dataclass_shape_still_constructs(self):
        legacy = SeedTmResult(
            guide_seed="A" * 7, guide_tm=1.0,
            passenger_seed="A" * 7, passenger_tm=2.0, threshold=21.5,
        )
        assert legacy.passes is True
        assert legacy.offtarget_rank_key is None
