"""Seed-duplex Tm off-target filter (Naito et al. 2009).

The 21.5 C threshold is valid only against the paper's exact constants, so they
are pinned. Seed definition, equation and validation: docs/design-rules.md
(Seed-duplex off-target Tm).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from core.sequence import BioSequence
from core.sirna import SiRNACandidate
from core.thermo import (
    NN_PARAMS_FREIER_1986,
    ZERO_CELSIUS_K,
    as_wc_rna,
    stacking_terms,
)

SEED_START = 2
SEED_END = 8
SEED_LENGTH = SEED_END - SEED_START + 1  # 7 nt

# Ui-Tei et al. 2022 (Genes 13:319) re-analysed the 26 siRNAs of the 2008 study
# over every possible subregion and found two regions with opposite effects.
# Both are reported, neither is a gate: the paper is correlational and states no
# threshold for either. See docs/design-rules.md.
#
# Positions 2-5: the strongest single predictor of off-target activity
# (r = -0.76 at 50 nM against r = -0.71 for 2-8). The authors attribute the
# difference to AGO2's helix-7, which kinks the guide between nt 6 and 7, so
# 2-5 sits immobile on the protein surface while 6-8 stays flexible and
# contributes little. Higher Tm means more off-target activity.
OFFTARGET_CORE = (2, 5)

# Positions 9-14: the opposite sign (r = +0.49), i.e. a *higher* Tm here means
# *less* off-target activity. Hypothesis of the authors: a GC-rich non-seed
# region forms random pairs with the off-target transcript and repels the siRNA.
# The paper reports 8-14 at 5 nM and 9-14 at 50 nM, so the bound is soft; the
# higher concentration is taken here.
NON_SEED_REGION = (9, 14)


def subregion(strand: BioSequence | str, start: int, end: int) -> str:
    """Positions start..end (1-based, inclusive, 5'->3') of a strand, as RNA.

    Ambiguity codes outside the window are ignored. Raises ValueError for an
    invalid window or a strand shorter than 'end', SequenceValidationError for
    an ambiguous window.
    """
    if not 1 <= start <= end:
        raise ValueError(f"Window positions are 1-based with start <= end; got {start}-{end}.")
    if isinstance(strand, BioSequence):
        text = strand.as_rna().seq
    else:
        text = "".join(str(strand).split()).upper()
    if len(text) < end:
        raise ValueError(
            f"A window of positions {start}-{end} needs a strand of at least "
            f"{end} nt; got {len(text)}."
        )
    return as_wc_rna(text[start - 1 : end])


def seed_region(strand: BioSequence | str) -> str:
    """Seed heptamer (positions 2-8, 5'->3') of a strand, as RNA."""
    return subregion(strand, SEED_START, SEED_END)


# Constants of Naito et al. 2009, taken verbatim. Do not tune.
SEED_HELIX_INIT_DS = -10.8

# The paper's rounded gas constant, not core.thermo's R_CAL.
SEED_GAS_CONSTANT = 1.987

SEED_TOTAL_STRAND_CONC_M = 100e-6
SEED_SODIUM_M = 0.1
SALT_CORRECTION_COEFFICIENT = 16.6

# A seed passes when its Tm is strictly below this.
SEED_TM_THRESHOLD_C = 21.5


def seed_duplex_tm(
    seq: BioSequence | str,
    total_strand_conc: float = SEED_TOTAL_STRAND_CONC_M,
    sodium: float = SEED_SODIUM_M,
) -> float:
    """Tm in degrees C of a seed duplex (Naito et al. 2009).

        Tm = 1000*dH / (S_init + dS + R*ln(Ct/4)) - 273.15 + 16.6*log10[Na+]

    dH and dS are the Freier stacking sums of the strand. The concentration and
    sodium arguments are for sensitivity checks only. Raises ValueError for a
    strand under 2 nt or a non-positive concentration.
    """
    if total_strand_conc <= 0:
        raise ValueError(
            f"Total strand concentration must be positive, got {total_strand_conc}."
        )
    if sodium <= 0:
        raise ValueError(f"Sodium concentration must be positive, got {sodium}.")

    rna = as_wc_rna(seq)
    if len(rna) < 2:
        raise ValueError(
            f"A seed duplex needs at least 2 nt to have a nearest-neighbor "
            f"step; got {len(rna)}."
        )
    dh, ds = stacking_terms(rna, params=NN_PARAMS_FREIER_1986)

    denominator = (
        SEED_HELIX_INIT_DS
        + ds
        + SEED_GAS_CONSTANT * math.log(total_strand_conc / 4.0)
    )
    kelvin = (1000.0 * dh) / denominator
    return (
        kelvin
        - ZERO_CELSIUS_K
        + SALT_CORRECTION_COEFFICIENT * math.log10(sodium)
    )


@dataclass(frozen=True)
class SeedTmResult:
    """Seed Tm of both strands of one candidate; passes only if both are below threshold."""

    guide_seed: str
    guide_tm: float
    passenger_seed: str
    passenger_tm: float
    threshold: float
    # Ui-Tei et al. 2022, reported next to the gate and never part of it. The
    # guide strand only: the two regions describe how the loaded guide behaves
    # at an off-target site, which the passenger reaches only if it is loaded -
    # a case the gate above already covers. Defaulted so a caller built against
    # the earlier shape still constructs.
    core_tm: float | None = None       # positions 2-5, higher = more off-target
    non_seed_tm: float | None = None   # positions 9-14, higher = LESS off-target

    @property
    def max_tm(self) -> float:
        """The higher of the two strands' Tm."""
        return max(self.guide_tm, self.passenger_tm)

    @property
    def offtarget_rank_key(self) -> tuple[float, float] | None:
        """Ordinal key for the Ui-Tei 2022 regions; larger sorts as lower risk.

        Negated 2-5 Tm first, then the 9-14 Tm: lexicographic, so the weaker
        predictor only breaks ties in the stronger one. No weights, because the
        source reports correlations and no threshold, and because combining the
        two numerically would require a calibration nobody has published.

        The pair 2-5 with 9-14 is the combination the paper found to improve on
        2-5 alone; combining 2-8 with 9-14 made its correlation worse, which is
        why the gate's own window is not used here.

        None when the values were not computed.
        """
        if self.core_tm is None or self.non_seed_tm is None:
            return None
        return (-self.core_tm, self.non_seed_tm)

    @property
    def guide_passes(self) -> bool:
        return self.guide_tm < self.threshold

    @property
    def passenger_passes(self) -> bool:
        return self.passenger_tm < self.threshold

    @property
    def passes(self) -> bool:
        """True when both strands are below the threshold."""
        return self.max_tm < self.threshold

    def __repr__(self) -> str:
        return (
            f"SeedTmResult(passes={self.passes}, "
            f"guide={self.guide_seed} {self.guide_tm:.1f}C, "
            f"passenger={self.passenger_seed} {self.passenger_tm:.1f}C, "
            f"threshold={self.threshold:.1f}C)"
        )


def seed_tm(
    candidate: SiRNACandidate, threshold: float = SEED_TM_THRESHOLD_C
) -> SeedTmResult:
    """Seed Tm of both strands of a candidate, plus the Ui-Tei 2022 regions.

    Raises ValueError for strands shorter than the widest window (14 nt).
    """
    guide_seed = seed_region(candidate.antisense)
    passenger_seed = seed_region(candidate.sense)
    guide = candidate.antisense
    return SeedTmResult(
        guide_seed=guide_seed,
        guide_tm=seed_duplex_tm(guide_seed),
        passenger_seed=passenger_seed,
        passenger_tm=seed_duplex_tm(passenger_seed),
        threshold=threshold,
        core_tm=seed_duplex_tm(subregion(guide, *OFFTARGET_CORE)),
        non_seed_tm=seed_duplex_tm(subregion(guide, *NON_SEED_REGION)),
    )
