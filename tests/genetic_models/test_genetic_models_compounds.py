"""Tests for compound annotation in check_genetic_models."""

from genmod.annotate_models.genetic_models import check_genetic_models
from genmod.vcf_tools import Genotype
from ped_parser import FamilyParser

SINGLETON_AFFECTED = [
    "#FamilyID\tSampleID\tFather\tMother\tSex\tPhenotype\n",
    "1\tproband\t0\t0\t1\t2\n",
]


def make_variant(gt: str, ps: str = None) -> dict:
    """Build a minimal variant in gene ABC for the sample 'proband'."""
    sample_field = gt if ps is None else f"{gt}:{ps}"
    return {
        "CHROM": "1",
        "annotation": {"ABC"},
        "FORMAT": "GT" if ps is None else "GT:PS",
        "proband": sample_field,
        "genotypes": {"proband": Genotype(GT=gt)},
    }


def annotate_pair(variant_1: dict, variant_2: dict, phased: bool) -> dict:
    families = FamilyParser(SINGLETON_AFFECTED).families
    batch = {"var_1": variant_1, "var_2": variant_2}
    check_genetic_models(batch, families, phased=phased)
    return batch


def assert_compound(batch: dict, expected: bool):
    for variant_id, other_id in (("var_1", "var_2"), ("var_2", "var_1")):
        variant = batch[variant_id]
        assert variant["inheritance_models"]["1"]["AR_comp"] is expected
        assert (other_id in variant["compounds"]["1"]) is expected


def test_singleton_unphased_pair_is_compound():
    batch = annotate_pair(make_variant("0/1"), make_variant("0/1"), phased=False)
    assert_compound(batch, expected=True)


def test_singleton_phased_cis_pair_is_not_compound():
    batch = annotate_pair(make_variant("0|1", ps="100"), make_variant("0|1", ps="100"), phased=True)
    assert_compound(batch, expected=False)


def test_singleton_phased_trans_pair_is_compound():
    batch = annotate_pair(make_variant("0|1", ps="100"), make_variant("1|0", ps="100"), phased=True)
    assert_compound(batch, expected=True)


def test_singleton_phased_different_phase_sets_is_compound():
    batch = annotate_pair(make_variant("0|1", ps="100"), make_variant("0|1", ps="200"), phased=True)
    assert_compound(batch, expected=True)


def test_singleton_cis_pair_without_phased_flag_is_compound():
    batch = annotate_pair(
        make_variant("0|1", ps="100"), make_variant("0|1", ps="100"), phased=False
    )
    assert_compound(batch, expected=True)
