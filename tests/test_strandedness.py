import unittest

from workflow.scripts.infer_strandedness import classify, parse_fractions


def report(forward, reverse):
    return (
        'Fraction of reads explained by "1++,1--,2+-,2-+": '
        f"{forward}\n"
        'Fraction of reads explained by "1+-,1-+,2++,2--": '
        f"{reverse}\n"
    )


class StrandednessTests(unittest.TestCase):
    def test_forward_reverse_and_unstranded_calls(self):
        self.assertEqual(classify(report(0.91, 0.04)).label, "forward")
        self.assertEqual(classify(report(0.02, 0.94)).label, "reverse")
        self.assertEqual(classify(report(0.46, 0.48)).label, "unstranded")

    def test_low_information_is_ambiguous(self):
        call = classify(report(0.12, 0.15))
        self.assertEqual(call.label, "ambiguous")
        self.assertEqual(call.confidence, "low_determined_fraction")

    def test_malformed_or_impossible_reports_fail(self):
        with self.assertRaisesRegex(ValueError, "both expected"):
            parse_fractions("not an RSeQC report")
        with self.assertRaisesRegex(ValueError, "invalid RSeQC"):
            parse_fractions(report(0.8, 0.8))


if __name__ == "__main__":
    unittest.main()
