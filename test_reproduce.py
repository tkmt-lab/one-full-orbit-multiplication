"""Positive and deliberately corrupted finite witnesses. Run with unittest."""

from copy import deepcopy
from itertools import product
import json
import unittest

from field import Field, Model
import reproduce
import replay


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(json.dumps({name: make() for name, make in reproduce.CHECKS.items()}))

    def reject(self, claim, alter):
        data = deepcopy(self.data[claim])
        alter(data)
        with self.assertRaises(ValueError):
            getattr(replay, "check_" + claim)(data)

    def test_all_examples(self):
        for name, row in self.data.items():
            getattr(replay, "check_" + name)(row)

    def test_base_field_tables(self):
        for q in (3, 4, 5, 7, 11, 13, 25):
            tab, poly = Field(q), replay.Arithmetic(q)
            for x, y in product(range(q), repeat=2):
                self.assertEqual(tab.mul(x, y), poly.times(x, y))
                self.assertEqual(tab.add(x, y), poly.add(x, y))
            for x in tab.nonzero:
                self.assertEqual(poly.times(x, tab.inverse[x]), 1)

    def test_bad_extension(self):
        with self.assertRaises(ValueError):
            Model(13, 4, 4)  # U^4 - 4 is reducible.
        with self.assertRaises(ValueError):
            Model(7, 4, 3)

    def test_projective_rescaling_and_duplicate(self):
        case = self.data["sextic"]["examples"][0]
        m = Model(7, 6, 3)
        forms, weights = deepcopy(case["forms"]), deepcopy(case["weights"])
        forms[0] = m.F.scale(2, forms[0])
        weights[0] = m.F.scale(m.F.div(1, 4), weights[0])
        m.check_weights(m.matrix(forms), weights)
        with self.assertRaisesRegex(ValueError, "repeated"):
            m.matrix(forms + [case["forms"][0]])

    def test_incomplete_orbit(self):
        case = self.data["sextic"]["examples"][0]
        with self.assertRaisesRegex(ValueError, "not closed"):
            Model(7, 6, 3).matrix(case["forms"][1:])

    def test_full_orbit_count(self):
        m = Model(7, 3, 3)
        first, second = m.orbit([1, 1, 1]), m.orbit([1, 1, 2])
        with self.assertRaisesRegex(ValueError, "number of full"):
            m.matrix(first + second)
        with self.assertRaisesRegex(ValueError, "number of full"):
            m.matrix([(1, 0, 0)])

    def test_cost_and_square_table(self):
        def wrong_ratio(data):
            data["q7_obstruction"][1]["ratios"][0][0] = 1
        def wrong_cost(data):
            data["examples"][0]["cost"] = 13
        def wrong_class(data):
            data["q7_obstruction"][1]["A"] = 1
        for change in (wrong_ratio, wrong_cost, wrong_class):
            self.reject("sextic", change)

    def test_explicit_weights(self):
        for index in range(3):
            def alter(data):
                row = data["examples"][index]
                w = row["weights"][0]
                w[0] = (w[0] + 1) % row["q"]
            self.reject("sextic", alter)

    def test_wrong_field_element(self):
        def boolean(data):
            data["examples"][0]["weights"][0][1] = False
        def negative(data):
            data["examples"][1]["forms"][0][0] = -1
        self.reject("degree", boolean)
        self.reject("degree", negative)

    def test_wrong_exclusion(self):
        def omit(data):
            data["exclusions"][1]["tested"] -= 1
        self.reject("degree", omit)

    def test_zero_separator(self):
        def zero(data):
            row = next(x for x in data["supports"] if not x["feasible"])
            row["separator"] = [0] * 9
        self.reject("cubic", zero)

    def test_incomplete_support_list(self):
        def duplicate(data):
            data["supports"][-1] = data["supports"][0]
        self.reject("cubic", duplicate)
        self.reject("cubic", lambda data: data["supports"].pop())

    def test_wrong_feasibility(self):
        def invert(data):
            data["supports"][0]["feasible"] = not data["supports"][0]["feasible"]
        self.reject("cubic", invert)

    def test_loss_and_deletion_list(self):
        def factor(data):
            row = next(x for x in data["deletions"] if "factor" in x)
            row["factor"] = row["factor"] % 6 + 1
        def change(data):
            data["deletions"][0]["after"] = not data["deletions"][0]["after"]
        self.reject("cubic", factor)
        self.reject("cubic", change)
        self.reject("cubic", lambda data: data["deletions"].pop())


if __name__ == "__main__":
    unittest.main()
