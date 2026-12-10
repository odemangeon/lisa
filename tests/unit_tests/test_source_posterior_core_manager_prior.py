"""Check prior-class registration without mutating the shared default registry."""

from unittest import TestCase
from unittest.mock import patch

from lisa.posterior.core.prior.core_prior import Manager_Prior
from lisa.posterior.core.prior.prior_function import UniformPrior


class TestMethods(TestCase):
    """Exercise a single private prior registry with automatic restoration."""

    def test_manage_priors_database(self) -> None:
        """Register and retrieve a prior class and reject an unknown category."""
        with patch.object(Manager_Prior, "instance", None):
            manager = Manager_Prior()
            self.assertEqual(manager.get_available_priors(), [])
            manager.add_available_prior(UniformPrior)
            category = UniformPrior.category
            self.assertEqual(manager.get_available_priors(), [category])
            self.assertTrue(manager.is_available_priortype(category))
            self.assertIs(manager.get_priorfunc_subclass(category), UniformPrior)
            self.assertFalse(manager.is_available_priortype("unknown"))
            with self.assertRaises(ValueError):
                manager.get_priorfunc_subclass("unknown")
