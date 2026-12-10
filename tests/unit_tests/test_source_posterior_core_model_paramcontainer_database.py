"""Check parameter container identity, lookup, replacement and ownership."""

from unittest import TestCase

from lisa.posterior.core.dataset_and_instrument.instrument import instrument_model_category
from lisa.posterior.core.model.instrument_container import InstrumentContainerInterface
from lisa.posterior.core.model.paramcontainers_database import ParamContainerDatabase
from lisa.posterior.exoplanet.dataset_and_instrument.rv import HARPS, SOPHIE_HE
from lisa.posterior.exoplanet.model.celestial_bodies import Planet, Star


class InstrumentDatabase(InstrumentContainerInterface, ParamContainerDatabase):
    """Provide the instrument-specific collection used by Core_Model."""

    def __init__(self) -> None:
        """Initialize generic containers before installing the instrument container."""
        ParamContainerDatabase.__init__(self)
        InstrumentContainerInterface.__init__(self)


class TestMethods(TestCase):
    """Exercise an independent collection of actual parameter containers."""

    def test_operations_standardparamcontainers(self) -> None:
        """Register stars and planets, reject duplicate storage keys and remove a star."""
        db = ParamContainerDatabase()
        star, b, c = Star(name="A"), Planet(name="b"), Planet(name="c")
        for container in (star, b, c):
            db.add_a_paramcontainer(container)
        self.assertCountEqual(db.paramcont_categories, [star.category, b.category])
        self.assertEqual(db.nb_of_paramcontainers, {star.category: 1, b.category: 2})
        replacement = Planet(name="b")
        with self.assertRaises(ValueError):
            db.add_a_paramcontainer(replacement)
        self.assertIs(db.paramcontainers[b.category][b.store_name], b)
        db.add_a_paramcontainer(replacement, force=True)
        self.assertIs(db.paramcontainers[b.category][b.store_name], replacement)
        db.rm_paramcontainer(star.store_name, star.category)
        self.assertEqual(db.nb_of_paramcontainers, {b.category: 2})
        self.assertTrue(db.isavailable_paramcontainer(b.store_name, b.category))
        self.assertFalse(db.isavailable_paramcontainer(star.store_name, star.category))

    def test_operations_instrumentparamcontainers(self) -> None:
        """Keep same-named models of distinct RV instruments in separate entries."""
        db = InstrumentDatabase()
        assignments = ((HARPS, "default"), (HARPS, "default1"), (SOPHIE_HE, "default"))
        for instrument, name in assignments:
            db.add_an_instrument_model(instrument=instrument, name=name)
        self.assertEqual(db.paramcont_categories, [instrument_model_category])
        self.assertEqual(len(db.inst_model_objects), 3)
        for instrument, name in assignments:
            full_name = instrument.full_name + "_" + name
            model = db.instruments[full_name]
            self.assertIs(model.instrument, instrument)
            self.assertEqual(model.store_name, full_name)
