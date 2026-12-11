"""Create shared run output paths without importing the analysis stack."""

from os import PathLike, getcwd, makedirs
from os.path import join


def get_def_output_folders(
    run_folder: str | PathLike[str] | None = None,
    output_folder: str | PathLike[str] | None = None,
) -> dict[str, str]:
    """Create the established exploration and analysis output tree.

    Parameters
    ----------
    run_folder : str or os.PathLike, optional
        Run directory containing the default outputs directory. The working
        directory is used if both inputs are omitted.
    output_folder : str or os.PathLike, optional
        Explicit path to the output tree.

    Returns
    -------
    dict of str to str
        Directories keyed by the existing exploration and analysis names.

    Raises
    ------
    ValueError
        If both directory arguments are supplied.
    OSError
        If the output directories cannot be created.
    """
    if (run_folder is not None) and (output_folder is not None):
        raise ValueError("You cannot provide both run_folder and output_folder.")
    if output_folder is None:
        if run_folder is None:
            run_folder = getcwd()
        output_folder = join(run_folder, "outputs")
    makedirs(output_folder, exist_ok=True)

    dict_output_folders = {}
    dict_output_folders["log"] = join(output_folder, "log")
    makedirs(dict_output_folders["log"], exist_ok=True)
    exploration_output_folder = join(output_folder, "exploration")
    makedirs(exploration_output_folder, exist_ok=True)
    dict_output_folders["pickles_explore"] = join(exploration_output_folder, "pickles")
    makedirs(dict_output_folders["pickles_explore"], exist_ok=True)
    dict_output_folders["dats"] = join(exploration_output_folder, "dats")
    makedirs(dict_output_folders["dats"], exist_ok=True)
    chain_analysis_output_folder = join(output_folder, "chain_analysis")
    makedirs(chain_analysis_output_folder, exist_ok=True)
    dict_output_folders["plots"] = join(chain_analysis_output_folder, "plots")
    makedirs(dict_output_folders["plots"], exist_ok=True)
    dict_output_folders["pickles_analyze"] = join(chain_analysis_output_folder, "pickles")
    makedirs(dict_output_folders["pickles_analyze"], exist_ok=True)
    dict_output_folders["tables"] = join(chain_analysis_output_folder, "tables")
    makedirs(dict_output_folders["tables"], exist_ok=True)

    return dict_output_folders
