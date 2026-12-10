"""Test names, prefixes and distinct scientific lookup representations."""

from unittest import TestCase

from lisa.tools.name import Name, Named, check_name, check_name_code, check_name_for_prohibitedchar


class TestMethods(TestCase):
    """Exercise name validation and the current Named/Name API."""

    def test_check_name_functions(self) -> None:
        """Preserve historical normalization of separators and prohibited characters."""
        self.assertEqual(check_name_for_prohibitedchar("blablabla", prohibitedchars="bl"), "aaa")
        self.assertEqual(check_name_for_prohibitedchar("blablabla", prohibitedchars="la"), "bbb")
        self.assertEqual(check_name("test"), "test")
        self.assertEqual(check_name("test_2"), "test2")
        self.assertEqual(check_name_code("test"), "test")
        self.assertEqual(check_name_code("test-2"), "test2")

    def test_class_Name(self) -> None:
        """Keep short, prefixed, recursive and code names distinct."""
        plain = Named("test")
        obj = Named("test", prefix=Name("M.", prefix="root"))
        self.assertEqual(plain.full_name, "test")
        self.assertEqual(obj.get_name(), "test")
        self.assertEqual(obj.get_name(include_prefix=True), "M._test")
        self.assertEqual(obj.full_name, "root_M._test")
        obj.name.prefix = "Mr"
        self.assertEqual(obj.full_name, "root_M._test")
        self.assertEqual(Named("test-code").code_name, "testcode")
        with self.assertRaises(AttributeError):
            obj.name = "replacement"
