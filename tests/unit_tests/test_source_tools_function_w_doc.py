"""Verify callable argument metadata and keyword forwarding."""

from unittest import TestCase

from lisa.tools.function_w_doc import DocFunction


class TestMethods(TestCase):
    """Check the read-only public contract for documented callables."""

    def test_basics(self) -> None:
        """Expose required/optional argument names and forward both forms."""
        def add_offset(value: float, *, offset: float = 2.0) -> float:
            """Return the test value plus its keyword-only offset."""
            return value + offset

        entry = DocFunction(add_offset, mand_kwargs_list=["value"], opt_kwargs_dict={"offset": 2.0})
        self.assertIs(entry.function, add_offset)
        self.assertEqual(entry.mand_kwargs_list, ["value"])
        self.assertEqual(entry.opt_kwargs_dict, {"offset": 2.0})
        self.assertEqual(entry.all_kwargs_list, ["value", "offset"])
        self.assertEqual(entry.function(1.0), 3.0)
        self.assertEqual(entry(1.0, offset=4.0), 5.0)
        with self.assertRaises(AttributeError):
            entry.function = None
        with self.assertRaises(AttributeError):
            entry.mand_kwargs_list = []
