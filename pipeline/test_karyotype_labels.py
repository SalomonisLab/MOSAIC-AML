"""Tests of the karyotype reader behind the labels of the fusion caller (pipeline/karyotype_labels.py).

Each case is a string the first version got wrong, or a rule the label now depends on (ELN 2022: complex karyotype, -7 / del(7q),
the class-defining abnormalities that exclude a karyotype from "complex")."""
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import karyotype_labels as K


def n(kar):
    return sum(K.abnormalities(kar).values())


def label(kar, other_class_defining=False):
    has, d7, comp = K.parse_iscn_complex_or_del7(kar)
    return K.complex_or_del7(has, d7, comp, K.class_defining(kar) or other_class_defining)


class SexChromosome(unittest.TestCase):
    def test_loss_of_the_y_is_one_abnormality_not_two(self):
        # 45,X,-Y: the X is the complement that is left, -Y is the abnormality. Counted twice, t(8;21) with loss of the Y was "complex".
        self.assertEqual(n("45,X,-Y,t(8;21)(q22;q22)[20]"), 2)
        self.assertEqual(n("45,X,-X,t(8;21)(q22;q22)[20]"), 2)
        self.assertEqual(n("45,X,-Y[20]"), 1)
        self.assertFalse(K.parse_iscn_complex_or_del7("45,X,-Y,t(8;21)(q22;q22)[20]")[2])

    def test_a_complement_with_no_explicit_token_is_still_one_abnormality(self):
        self.assertEqual(n("45,X[20]"), 1)
        self.assertEqual(n("47,XXY,+8[20]"), 2)
        self.assertEqual(n("46,XY,t(8;21)(q22;q22)[20]"), 1)

    def test_three_real_abnormalities_with_a_lost_y_are_still_three(self):
        self.assertEqual(n("45,X,-Y,t(8;21)(q22;q22),del(9)(q22)[20]"), 3)
        self.assertTrue(K.parse_iscn_complex_or_del7("45,X,-Y,del(5)(q13q33),-17[20]")[2])


class Sidelines(unittest.TestCase):
    def test_a_sideline_written_idem_carries_the_stemline(self):
        # 3 abnormalities in the second clone: the two of the stemline and +18
        kar = "47,XY,del(5)(q13q33),+19[4]/48,idem,+18[5]"
        self.assertEqual(n(kar), 3)
        self.assertTrue(K.parse_iscn_complex_or_del7(kar)[2])
        self.assertEqual(label(kar), 1.0)

    def test_the_modal_number_glued_to_idem_is_read(self):
        kar = "46,XX,del(5)(q13q33)[3]/48idem,-17,+i(17)(q10)[14]"
        self.assertEqual(n(kar), 3)

    def test_sdl_refers_to_the_previous_or_the_numbered_sideline(self):
        kar = "46,XY,del(5)(q13)[3]/47,idem,+8[5]/48,sdl1,+21[4]"
        self.assertEqual(n(kar), 3)                                  # del(5), +8, +21
        kar = "46,XY,del(5)(q13)[3]/47,idem,+8[5]/47,idem,+21[4]"
        self.assertEqual(n(kar), 2)                                  # the third clone is the stemline plus +21 only

    def test_clones_that_do_not_share_are_not_added(self):
        self.assertEqual(n("46,XY,del(5)(q13)[10]/47,XY,+8[5]"), 1)


class Deletion7(unittest.TestCase):
    def test_monosomy_7_and_deletion_of_7q(self):
        for kar in ("45,XY,-7[20]", "45,XX,-7,t(3;5)", "46,XY,del(7)(q22q36)[20]", "46,XY,del(7)(q22)[20]", "46,XY,del(7q)[20]"):
            self.assertTrue(K.parse_iscn_complex_or_del7(kar)[1], kar)

    def test_derivatives_isochromosomes_and_short_arm_deletions_are_not(self):
        for kar in ("46,XY,der(7)t(7;12)(q36;p13)[20]", "46,XY,i(7)(q10)[20]", "46,XY,del(7)(p11.2)[20]", "46,XY,add(7)(q32)[20]", "46,XY,-17[20]"):
            self.assertFalse(K.parse_iscn_complex_or_del7(kar)[1], kar)


class Complexity(unittest.TestCase):
    def test_three_abnormalities_and_the_word_complex(self):
        self.assertTrue(K.parse_iscn_complex_or_del7("46,XY,-5,-7,+8[20]")[2])
        self.assertTrue(K.parse_iscn_complex_or_del7("Complex karyotype")[2])
        self.assertFalse(K.parse_iscn_complex_or_del7("46,XY,-5,+8[20]")[2])

    def test_cell_counts_chimerism_and_normal_clones_do_not_count(self):
        self.assertEqual(n("46,XY,t(8;21)(q22;q22),del(9)(q22)[cp20]"), 2)
        self.assertEqual(n("46,XY,t(8;21)(q22;q22)[15]/46,XY[5]"), 1)
        self.assertEqual(n("46,XX[20]"), 0)
        self.assertEqual(n("46,XY,inv(9)(p11q13)c[20]"), 0)

    def test_a_hyperdiploid_karyotype_of_gains_only_is_not_complex(self):
        self.assertFalse(K.parse_iscn_complex_or_del7("50,XY,+4,+8,+21,+22[20]")[2])
        self.assertFalse(K.parse_iscn_complex_or_del7("48,XY,+8,+8,+21[20]")[2])
        self.assertTrue(K.parse_iscn_complex_or_del7("50,XY,+4,+8,+21,del(5)(q13q33)[20]")[2])
        self.assertTrue(K.parse_iscn_complex_or_del7("45,XY,-7,+8,+21[20]")[2])

    def test_missing_karyotypes_have_no_label(self):
        for kar in ("", "nan", "Not done", None, "no metaphases"):
            self.assertEqual(K.parse_iscn_complex_or_del7(kar), (False, False, False), kar)
            self.assertIsNone(K.complex_or_del7(*K.parse_iscn_complex_or_del7(kar), False))


class ClassDefining(unittest.TestCase):
    def test_each_class_defining_abnormality_is_found(self):
        for kar in ("46,XX,t(15;17)(q24;q21)[20]", "46,XY,t(8;21)(q22;q22)[20]", "46,XY,inv(16)(p13q22)[20]", "46,XY,t(16;16)(p13;q22)[20]",
                    "46,XY,t(9;11)(p22;q23)[20]", "46,XX,t(4;11)(q21;q23)[20]", "46,XX,t(6;9)(p23;q34)[20]", "46,XY,inv(3)(q21q26)[20]",
                    "46,XY,t(3;3)(q21;q26)[20]", "46,XX,t(9;22)(q34;q11.2)[20]", "46,XX,t(1;22)(p13;q13)[20]", "46,XY,t(8;16)(p11;p13)[20]",
                    "46,XY,t(5;11)(q35;p15)[20]", "MLL rearranged", "46,XY,11q23 rearrangement"):
            self.assertTrue(K.class_defining(kar), kar)

    def test_other_karyotypes_are_not(self):
        for kar in ("46,XY,del(5)(q13q33),-7[20]", "46,XY,add(11)(q23)[20]", "46,XY,del(11)(q23)[20]", "46,XY,t(10;11)(p13;q21)[20]",
                    "46,XY,t(2;11)(p21;p15)[20]", "46,XX[20]", "45,X,-Y[20]"):
            self.assertFalse(K.class_defining(kar), kar)

    def test_core_binding_factor_with_extra_abnormalities_is_not_complex(self):
        # three abnormalities by count, but t(8;21) defines its class: not "complex" in the ELN sense
        kar = "45,X,-Y,t(8;21)(q22;q22),del(9)(q22)[20]"
        self.assertTrue(K.parse_iscn_complex_or_del7(kar)[2])
        self.assertEqual(label(kar), 0.0)
        # the same count without a class-defining abnormality is
        self.assertEqual(label("45,X,-Y,del(5)(q13q33),del(9)(q22)[20]"), 1.0)
        # -7 next to a class-defining abnormality does not make it adverse either
        self.assertEqual(label("45,XY,-7,t(8;21)(q22;q22)[20]"), 0.0)
        self.assertEqual(label("45,XY,-7[20]"), 1.0)

    def test_a_cohorts_own_flag_for_a_class_defining_abnormality_excludes_too(self):
        # the karyotype string does not show the fusion (cryptic), the cohort's clinical column does
        self.assertEqual(label("46,XY,del(5)(q13q33),-17,+8[20]", other_class_defining=True), 0.0)
        self.assertEqual(label("46,XY,del(5)(q13q33),-17,+8[20]"), 1.0)


class Kmt2aTranslocation(unittest.TestCase):
    def test_chromosome_11_breakpoint_in_q22_to_q23_is_kmt2a(self):
        for text in ("t(10;11)(p12;q23)", "t(10;11)(p12;q23.2), t(10;11)(p12;q23), inv11q23.1", "t(11;19)(q23.3;p13.3), inv1p21.1-p11.1, t(19;11)(q13.12;q23.3)",
                     "t(10;11)(p13~p15;q22~23)", "46,XX,t(4;11)(q21;q23)[20]", "t(11;6)(q23;q27)"):
            self.assertIs(K.kmt2a_translocation(text), True, text)

    def test_a_chromosome_11_breakpoint_elsewhere_is_not(self):
        for text in ("t(10;11)(p12;q14)", "t(11;5)(p15.5;q35)", "t(10;11)(p13;q21)", "der(10)t(10;11)(q26;q13)"):
            self.assertIs(K.kmt2a_translocation(text), False, text)

    def test_no_translocation_with_chromosome_11_says_nothing(self):
        for text in ("", "dup13q34", "46,XY,del(11)(q23)[20]", "t(16;16)(p13.11;q22.1)", None):
            self.assertIsNone(K.kmt2a_translocation(text), text)


if __name__ == "__main__":
    unittest.main(verbosity=2)
