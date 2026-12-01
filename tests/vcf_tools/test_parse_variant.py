from genmod.vcf_tools import get_variant_id


class TestGetVariantId:
    def test_get_variant_id(self):
        variant = {"CHROM": "1", "POS": "10", "REF": "A", "ALT": "G"}
        assert get_variant_id(variant) == "1_10_A_G"

    def test_get_variant_id_sv_ins(self):
        variant = {"CHROM": "1", "POS": "10", "REF": "N", "ALT": "<INS>"}
        assert get_variant_id(variant) == "1_10_N_INS"

    def test_get_variant_id_sv_end(self):
        variant = {
            "CHROM": "1",
            "POS": "10",
            "REF": "N",
            "ALT": "<DEL>",
            "info_dict": {"END": "20"},
        }
        assert get_variant_id(variant) == "1_10_N_DEL_END20"

    def test_get_variant_id_sv_svlen(self):
        variant = {
            "CHROM": "1",
            "POS": "10",
            "REF": "N",
            "ALT": "<DEL>",
            "info_dict": {"SVLEN": "-10"},
        }
        assert get_variant_id(variant) == "1_10_N_DEL_SVLEN-10"

    def test_get_variant_id_sv_end_over_svlen(self):
        variant = {
            "CHROM": "1",
            "POS": "10",
            "REF": "N",
            "ALT": "<DEL>",
            "info_dict": {"END": "20", "SVLEN": "-10"},
        }
        assert get_variant_id(variant) == "1_10_N_DEL_END20"

    def test_get_variant_id_sv_dup_tandem(self):
        variant = {"CHROM": "1", "POS": "10", "REF": "N", "ALT": "<DUP:TANDEM>"}
        assert get_variant_id(variant) == "1_10_N_DUPTANDEM"

    def test_get_variant_id_sv_bdn(self):
        variant = {"CHROM": "1", "POS": "10", "REF": "A", "ALT": "T[6:134717462["}
        assert get_variant_id(variant) == "1_10_A_T6134717462"

    def test_get_variant_id_nonsymbolic_sv_svlen(self):
        variant = {
            "CHROM": "chr1",
            "POS": "66265",
            "REF": "N",
            "ALT": "A",
            "info_dict": {"SVTYPE": "INS", "SVLEN": "250"},
        }
        assert get_variant_id(variant) == "chr1_66265_N_A_SVLEN250"

    def test_get_variant_id_nonsymbolic_sv_end(self):
        variant = {
            "CHROM": "chr16",
            "POS": "1",
            "REF": "G",
            "ALT": "A",
            "info_dict": {"SVTYPE": "DEL", "END": "1001"},
        }
        assert get_variant_id(variant) == "chr16_1_G_A_END1001"

    def test_get_variant_id_sv_end_equals_pos_uses_svlen(self):
        variant = {
            "CHROM": "chr1",
            "POS": "66265",
            "REF": "N",
            "ALT": "A",
            "info_dict": {"SVTYPE": "INS", "END": "66265", "SVLEN": "251"},
        }
        assert get_variant_id(variant) == "chr1_66265_N_A_SVLEN251"

    def test_get_variant_id_snv_with_end_unchanged(self):
        variant = {
            "CHROM": "1",
            "POS": "10",
            "REF": "A",
            "ALT": "G",
            "info_dict": {"END": "10"},
        }
        assert get_variant_id(variant) == "1_10_A_G"
