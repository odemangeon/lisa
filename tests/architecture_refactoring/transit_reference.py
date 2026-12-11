"""Access the legacy generated primary transit directly on an observed grid."""

from lisa import Posterior
from lisa.posterior.core.model.datasim_docfunc import DatasimDocFunc


def observed_transit(posterior: Posterior, dataset_name: str) -> DatasimDocFunc:
    """Build the actual generated b_tr for one dataset, with batman prebound.

    Parameters
    ----------
    posterior : Posterior
        Legacy configuration with its datasets still accessible.
    dataset_name : str
        Exact name of the selected EulerCam dataset.

    Returns
    -------
    DatasimDocFunc
        Direct generated function with its own local parameter order. It
        returns the primary flux perturbation on the observed time grid.
    """
    dataset = posterior.dataset_db[dataset_name]
    model = posterior.model
    instrument = model.get_instmod(dataset_name)
    return model.get_instcat_model("LC").datasim_creator(
        [instrument], [dataset], get_times_from_datasets=True, dataset_db=posterior.dataset_db,
    )["b_tr"]
