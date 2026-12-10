"""Test the current instrument-level database indexing and query API."""

from unittest import TestCase

from lisa.tools.database_with_instrument_level import DatabaseInstLevel


class TestMethods(TestCase):
    """Test indexed access and queries using current category-qualified keys."""

    def setUp(self) -> None:
        """Create a fresh, writable instrument database per test."""
        self.db = DatabaseInstLevel(object_stored="test")

    def test_add_rm_get_instcatlevel(self) -> None:
        """Enumerate and remove populated categories."""
        self.db["RV"]
        self.db["LC"]
        self.assertCountEqual(self.db.inst_fullcategories, ["RV", "LC"])
        self.db.pop("RV")
        self.assertEqual(self.db.inst_fullcategories, ["LC"])

    def test_add_rm_get_instnamelevel(self) -> None:
        """Enumerate instrument names scoped to their categories."""
        for category, instruments in (("RV", ("HARPS", "SOPHIE")), ("LC", ("CoRoT", "Kepler"))):
            for instrument in instruments:
                self.db[category][instrument]
            self.assertCountEqual(self.db.get_instnames(inst_fullcat=category), instruments)
        self.db["RV"].pop("HARPS")
        self.assertEqual(self.db.get_instnames(inst_fullcat="RV"), ["SOPHIE"])

    def test_add_rm_get_instmodellevel(self) -> None:
        """Scope model names and handle a missing instrument."""
        self.db["RV"]["HARPS"]["default"]
        self.db["RV"]["HARPS"]["test"]
        self.db["LC"]["CoRoT"]["default"]
        self.assertCountEqual(self.db.get_instmodels(inst_fullcat="RV", inst_name="HARPS"), ["default", "test"])
        self.assertEqual(self.db.get_instmodels(inst_fullcat="RV", inst_name="SOPHIE"), [])
        self.assertEqual(self.db.get_instmodels(inst_fullcat="LC", inst_name="CoRoT"), ["default"])
        self.db["RV"]["HARPS"].pop("test")
        self.assertEqual(self.db.get_instmodels(inst_fullcat="RV", inst_name="HARPS"), ["default"])

    def test_addget_object(self) -> None:
        """Keep the nested and fully qualified lookup paths equivalent."""
        self.db["RV"]["HARPS"]["default"] = "test"
        self.assertEqual(self.db["RV"]["HARPS"]["default"], "test")
        self.assertEqual(self.db["RV_HARPS_default"], "test")

    def test_hasatleast1instmod(self) -> None:
        """Distinguish instruments with models from empty or missing entries."""
        self.db["RV"]["HARPS"]["default"] = "test"
        self.db["RV"]["SOPHIE"]
        self.assertTrue(self.db.hasatleast1instmod())
        self.assertTrue(self.db.hasatleast1instmod(inst_name="HARPS", inst_fullcat="RV"))
        self.assertTrue(self.db.hasatleast1instmod(inst_fullcat="RV"))
        self.assertTrue(self.db.hasatleast1instmod(inst_name="HARPS"))
        self.assertFalse(self.db.hasatleast1instmod(inst_name="SOPHIE"))
        self.assertFalse(self.db.hasatleast1instmod(inst_fullcat="LC"))
