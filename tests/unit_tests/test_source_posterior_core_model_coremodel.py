"""Check the minimal Core_Model contract for builder-facing metadata."""

from unittest import TestCase

from lisa.posterior.core.config_file import ConfigFile
from lisa.posterior.core.instmodel4dataset import Instmodel4Dataset
from lisa.posterior.core.model.core_model import Core_Model
from lisa.posterior.exoplanet.model.celestial_bodies import Planet, Star
from lisa.tools.default_folders_data_run import RunFolder


class MinimalModel(Core_Model):
    """Provide required model declarations with no scientific components."""

    __category__ = "FakeModel"
    __instcat_model_classes__ = []
    __noise_model_classes__ = []
    __has_model_paramfile__ = False


class TestMethods(TestCase):
    """Exercise metadata and collection contracts on a fresh minimal model."""

    def setUp(self) -> None:
        """Create an independent model with empty bindings and explicit config objects."""
        self.model = MinimalModel("test", Instmodel4Dataset(), RunFolder("test"), ConfigFile())

    def test_basics(self) -> None:
        """Retain model category and name metadata as read-only attributes."""
        self.assertEqual(MinimalModel.category, "FakeModel")
        self.assertEqual(self.model.category, "FakeModel")
        self.assertEqual(self.model.get_name(), "test")
        with self.assertRaises(AttributeError):
            self.model.name = "other"
        with self.assertRaises(AttributeError):
            self.model.category = "other"

    def test_manage_paramcontainers(self) -> None:
        """Add and remove containers while retaining correct category counts."""
        self.model.add_a_paramcontainer(Star(name="A"))
        self.model.add_a_paramcontainer(Planet(name="b"))
        self.model.add_a_paramcontainer(Planet(name="c"))
        for name, category in (("A", "stars"), ("b", "planets"), ("c", "planets")):
            self.assertTrue(self.model.isavailable_paramcontainer(name=name, category=category))
        counts = self.model.nb_of_paramcontainers
        self.assertEqual(counts["stars"], 1)
        self.assertEqual(counts["planets"], 2)
        self.model.rm_paramcontainer(name="c", category="planets")
        self.assertFalse(self.model.isavailable_paramcontainer(name="c", category="planets"))
        self.assertEqual(self.model.nb_of_paramcontainers, dict(counts, planets=1))
