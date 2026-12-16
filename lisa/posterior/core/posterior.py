"""
posterior module.

The objective of this package is to provides the core Posterior class.

@ DONE:
    - Posterior.__init__: Doc and UT
    - Posterior.data_folder: Doc and UT
    - Posterior.hasdata_folder: Doc and UT
    - Posterior.dataset_db: Doc and UT
    - Posterior._add_a_dataset: Doc and UT
    - Posterior.rm_dataset: Doc and UT
    - Posterior.add_a_dataset_from_path: Doc and UT
    - Posterior.add_datasets_from_datasetsfile: Doc and UT
@TODO:
    - functions to visualize the content of the dataset database
    - function to add datasets from a folder.
    - add_model, rm_model
    - get_lnprior, get_lnlike, get_lnpost
"""
from loguru import logger
from numpy import inf, isfinite, ones_like, sqrt, array, argsort, any, diff, ceil, concatenate, isnan
from dill import dump, load
from os.path import join
from os import getcwd, chdir
from textwrap import dedent
from copy import copy, deepcopy
from pprint import pformat
from collections import OrderedDict
from numbers import Integral
from pathlib import Path
from typing import TYPE_CHECKING, Literal

from .config_file import ConfigFileAttr
from .dataset_and_instrument.manager_dataset_instrument import Manager_Inst_Dataset
from .instmodel4dataset import Instmodel4DatasetAttr, Instmodel4Dataset
from .database_instlevelsanddataset import DstDbLockAttr
from .dataset_and_instrument.dataset_database import DatasetDatabase, DatasetDbAttr
from .model import par_vec_name
from .model.datasimulator_timeseries_toolbox import time_vec, l_time_vec
from .database_func import DatabaseFunc, DatabaseInstLvlDataset
from .likelihood_posterior_docfunc import LikelihoodPosteriorDocFunc
from ..exoplanet.model.gravgroup.model import GravGroup
from ...tools.name import Named
from ...tools.default_folders_data_run import RunFolderAttr
from ...tools.function_w_doc import DocFunction
from ...tools.human_machine_interface.standard_questions import ask4CreationDefaultFile
from ...tools.time_series_toolbox import get_time_supersampled, average_supersampled_values
from ...tools.miscellaneous import spacestring_like, look4file_withdeffolder
# Import registry setup for the legacy and configured Python configuration loaders.
from ...setup import dataset_inst, prior

if TYPE_CHECKING:
    from .configured_posterior import ConfiguredPosterior


manager_inst_dst = Manager_Inst_Dataset()

alldtst_key = DatabaseFunc._alldtst_key


class Posterior(Named, RunFolderAttr, DstDbLockAttr, ConfigFileAttr):
    """Posterior is the main class of lisa.

    It allows to define the datasets that you want to analyse, the model that you want to use to analyse
    these datasets, the noise models that you want to use. Finally, it produces function to simulate
    the datasets (datasimulators), logn priors (lnpriors), logn likelihoods (lnlikelihoods) and logn
    posteriors (lnposteriors).

    An instance of posterior has the following set of attributes:
    - dataset_db: Database for the datasets (empty at init - see definition lisa.posterior.dataset_and_instrument)
    - name: Instance of Name (fully defined at init - see definition lisa.tools.name)
    - run_folder: Define the "run" folder (can be defined at init or later - see definition lisa.tools.default_folders_data_run).
        Folder where the parameter files should be.
    - model: Instance of a Subclass of Core_Model (None at init - see CoreModel definition lisa.posterior.core.model.core_model)
        This should be defined after initialisation using the define_model method.
    - datasetsfile_db: Database containing the content of the dataset file (empty at init - see definition
        lisa.posterior.core.datasetsfile_dbs).
    - datasimulators: Database containing the datasimulator functions.
    - lnpriors: Database containing the lnprior functions.
    - lnlikelihoods: Database containing the lnlikelihood functions.
    - lnposteriors: Database containing the lnposterior functions.

    The traditional sequence of use is:
    >>> post_instance = Posterior(object_name="HD209458")
    >>> post_instance.dataset_db.data_folder = "data_folder"  # Defines the folder where the dataset files are.
    >>> post_instance.run_folder = "run_folder"  # Defines the folder where the parameter files are/will be.
    >>> post_instance.load_datasetsfile("datasets.txt")  # Create the file defining the datasets to be used
    # and the associated instrument and noise models
    >>> post_instance.define_model(category="GravitionalGroups", name="HD209458", stars=1, planets=1)
    # Define the model that you want to use to interpret the data. The arguments depends on the model
    # that you want to use.
    >>> post_instance.model.create_instcat_paramfile()  # Create parameter files specific to the instrument
    # categories used by the datasets to analyse.
    >>> post_instance.model.load_instcat_paramfile()  # Load the parameter files specific to the instrument
    # categories used by the datasets to analyse.
    >>> post_instance.model.set_parametrisation(parametrisation="EXOFAST")  # Define the parametrisation
    # to be used
    >>> post_instance.model.create_parameter_file("param_file.py")  # Create the file defining the priors
    # to be used for each main parameter of the model.
    >>> post_instance.model.load_parameter_file()  # Load the parameter file defining the priors to be used
    # for each main parameter.
    >>> post_instance.create_datasimulators()  # Create the datasimulator functions
    >>> post_instance.create_lnlikelihoods()  # Create the lnlikelihood functions
    >>> post_instance.create_individal_lnpriors()  # Create the individual lnprior functions
    >>> post_instance.create_lnpriors()  # Create the lnprior functions
    >>> post_instance.create_lnposteriors()  # Create the lnposterior functions.
    """

    __model_classes = [GravGroup, ]

    msg_err_datasetdb_notlocked = "You can't use this function if the dataset_db is not frozen."

    #############################
    ## Methods for user interface
    #############################

    def __init__(self):
        """Init method for the Posterior class.

        Arguments
        ---------
        data_folder     : str
            Specify the folder where the data can be found
        run_folder      : str
            Specify the folder where the run files are/will be located
        """
        # Initialize the configuration file attribute
        ConfigFileAttr.__init__(self)        
        
    @classmethod
    def from_config(
        cls, config_path: str | Path, *, backend: Literal["legacy", "configured"] = "legacy",
    ) -> "Posterior | ConfiguredPosterior":
        """Build a scientific posterior from an executable Python configuration.

        Parameters
        ----------
        config_path : str or pathlib.Path
            Python configuration path. Relative paths in the configuration
            follow the legacy working-directory rules.
        backend : {'legacy', 'configured'}, optional
            The default uses the legacy configuration and authoring workflow.
            Select 'configured' to build primary transits, analytic phase
            curves, eclipses and ordered residual splines with independent
            additive Gaussian scoring for the supported model families.

        Returns
        -------
        Posterior or ConfiguredPosterior
            The legacy facade with its scalar function family, or the
            configured evaluator with canonical input order in `layout.names`,
            independent prior and likelihood methods, and `with_blobs`.

        Raises
        ------
        ValueError
            If the backend is unknown or the selected configuration is invalid
            or outside the selected backend's supported scope.
        FileNotFoundError
            If the configured backend cannot find the configuration file.
        ImportError
            If the selected scientific implementation is unavailable.
        """
        if backend == "configured":
            from .configured_posterior import ConfiguredPosterior
            from .resolve_run import _resolve

            spec, sources = _resolve(config_path, capture_sources=True)
            return ConfiguredPosterior(spec, sources=sources)
        if backend != "legacy":
            raise ValueError(f"Unknown posterior backend {backend!r}. Choose 'legacy' or 'configured'.")
        posterior = cls()
        posterior.configure_posterior(str(config_path))
        posterior.create_allfunctions()
        return posterior

    def configure_posterior(self, path_config_file=None, ask_before_adding=False, config_logger=None, cluster=False):
        """Configure the whole posterior using the configuration file.

        The configuration file contains all the configuration for the analysis
        - The list of dataset to analyze
        - All the model configuration
        - All the likelihood configuration
        - The priors of the parameter

        Argument
        --------
        path_config_file   : str
            Path to the configuration file
        cluster         : bool
            Whether or not you are running the code on a cluster where interactions with the
            user is not possible. In this case, you need to have all the configurations files
            already defined.
        """
        logger.info(f"Look for configuration file.")
        self.config_file.path = look4file_withdeffolder(file_path=path_config_file, default_folder=None)
        # If doesn't exists offer the possibility to create a default one
        if self.config_file.path is None:
            logger.info(f"Config file doesn't exist (path provided was {path_config_file})")
            default_file_content = f"# Configuration file for LISA analysis.\n"
            self.config_file.path = ask4CreationDefaultFile(path_file=path_config_file, default_file_content=default_file_content, default_folder=None)

        self._configure(ask_before_adding=ask_before_adding, config_logger=config_logger)

    def _configure(self, *, ask_before_adding: bool = False, config_logger=None) -> None:
        """Load datasets, model options and parameters from the current source.

        Parameters
        ----------
        ask_before_adding : bool, optional
            Ask permission before adding sections to an editable source.
        config_logger : logging.Logger or loguru.Logger, optional
            Logger for the configuration source.

        Notes
        -----
        This populates the instance's configuration state. Scientific
        function generation is performed by separate methods.
        """
        logger.info(f"Load object name and folders.")
        self._load_config(config2load='objectnameNfolders', ask_before_adding=ask_before_adding, config_logger=config_logger)

        logger.info(f"Load datasets.")
        self._load_config(config2load='datasets', ask_before_adding=ask_before_adding, config_logger=config_logger)

        logger.info(f"Load instrument models definition.")
        instmodel4dataset = self._load_config(config2load='instmoddef', ask_before_adding=ask_before_adding, config_logger=config_logger)
        self.dataset_db.lock()

        logger.info("Load model category definition.")
        self._load_config(config2load='modelcatdef', instmodel4dataset=instmodel4dataset, ask_before_adding=ask_before_adding, config_logger=config_logger)

        self.model._configure_model(ask_before_adding=ask_before_adding)

        self.model._configure_noisemodel(ask_before_adding=ask_before_adding)

        logger.info("11. Set parametrisation of the model")
        self.model.set_parametrisation()

        logger.info("12. Create and modify the paramerisation file")
        self.model._configure_parameters(ask_before_adding=ask_before_adding)

    ############################################################
    ## Methods and properties used by the user interface methods
    ############################################################

    # Methods for the object name part of the config file
    ##################################################

    def __add_default_config_var_objectnameNfolders(self, file):
        file.write("\n##############")
        file.write("\n## Object name")
        file.write("\n##############")
        file.write("\n# Give a name to the object that you are studying. DO NOT use _")
        file.write("\n\nobject_name = 'Object'\n")
        file.write("\n##########")
        file.write("\n## Folders")
        file.write("\n##########")
        file.write("\n\nrun_folder = None")
        file.write("\n\ndata_folder = None")  

    def __config_var_exist_objectnameNfolders(self, dico_config_file):
        return all([var_name in dico_config_file for var_name in ['object_name', 'run_folder', 'data_folder']])

    def __load_config_var_content_objectnameNfolders(self, dico_config_file, **kwargs):
        object_name = dico_config_file['object_name']
        # Check that the content is valid
        assert isinstance(object_name, str)
        # Load it
        Named.__init__(self, name=object_name)

        run_folder = dico_config_file['run_folder']
        assert isinstance(run_folder, str) or (run_folder is None)
        # Init the run_folder (needs to be after Named.__init__ as it uses the object_name)
        RunFolderAttr.__init__(self, run_folder=run_folder)

        data_folder = dico_config_file['data_folder']
        assert isinstance(data_folder, str) or (data_folder is None)
        # Define two locks: dataset_lock and database_lock
        DstDbLockAttr.__init__(self, lock_dataset=None, lock_database=None, use_samelock=False)
        # Initialize the dataset database attribute and assign it dataset_lock
        DatasetDbAttr.__init__(self, dataset_db=DatasetDatabase(object_name=self.object_name, data_folder=data_folder, lock=self.get_dataset_Lock_instance()))

    # Methods for the datasets part of the config file
    ##################################################

    def __add_default_config_var_datasets(self, file):
        file.write("\n\n###########\n## Datasets\n###########\n\n# List of the paths to the dataset files that you want to use\n")
        file.write(f"l_dataset = []\n")    

    def __config_var_exist_datasets(self, dico_config_file):
        return 'l_dataset' in dico_config_file    

    def __load_config_var_content_datasets(self, dico_config_file, **kwargs):
        datasets_var = dico_config_file['l_dataset']
        # Check that the content is valid
        assert isinstance(datasets_var, list)
        assert all([isinstance(dst, str) for dst in datasets_var])
        # Load it
        self.dataset_db._add_datasets_from_listdatasetpath(dico_config_file['l_dataset'])

    # Methods for the instrument model definition part of the config file
    #####################################################################
    def __add_default_config_var_instmoddef(self, file):
        file.write("\n##############################\n## Instrument model definition\n##############################\n"
                   "# Define which instrument model you want to use for each dataset\n"
                   "# By default each instrument is modeled by one instrument model which is used for all the datasets of this instrument\n"
                   "# This is imposed by the fact that below all datasets have the same instrument model short name 'inst'.\n"
                   "# If you want to model one dataset of an instrument with a different instrument model from the others change 'inst' into whatever else you want (for example 'inst0').\n"
                   )
        dico = self.dataset_db.get_datasetnbs(inst_name=None, inst_fullcat=None, sortby_instname=True, sortby_instfullcat=True)
        instmoddef = {}
        for inst_fullcat in dico:
            for inst_name in dico[inst_fullcat]:
                l_dst_nb = dico[inst_fullcat][inst_name]
                dico[inst_fullcat][inst_name] = {dst_nb: "inst" for dst_nb in l_dst_nb}
            instmoddef[inst_fullcat] = dict(dico[inst_fullcat])
        tab_instmoddef = spacestring_like('d_inst_model_def' + " = ")
        file.write("{instmoddef} = {content}\n".format(instmoddef='d_inst_model_def',
                                                       content=pformat(instmoddef, compact=True).replace('\n', f'\n{tab_instmoddef}')
                                                       )
                   )
        
    def __config_var_exist_instmoddef(self, dico_config_file):
        return 'd_inst_model_def' in dico_config_file

    def __load_config_var_content_instmoddef(self, dico_config_file, **kwargs):
        instmoddef_var = dico_config_file['d_inst_model_def']
        # Check that the content is valid
        if not(isinstance(instmoddef_var, dict)):
            raise TypeError(f"d_inst_model_def should be a dict, got {type(instmoddef_var)}")
        if not(set(instmoddef_var.keys()) == set(self.dataset_db.inst_fullcategories)):
            raise ValueError("The set of instrument full categories in d_inst_model_def should be equal to the set of instrument categories in the dataset_database. "
                             f"Got set(d_inst_model_def.keys())={set(instmoddef_var.keys())} "
                             f"while set(self.dataset_db.inst_fullcategories)={set(self.dataset_db.inst_fullcategories)}"
                             )
        for inst_fullcat in instmoddef_var:
            if not(isinstance(instmoddef_var[inst_fullcat], dict)):
                raise TypeError(f"d_inst_model_def[{inst_fullcat}] should be a dict, got {type(instmoddef_var[inst_fullcat])}")
            if not(set(instmoddef_var[inst_fullcat].keys()) == set(self.dataset_db.get_instnames(inst_fullcat=inst_fullcat))):
                raise ValueError(f"The set of instrument names in d_inst_model_def[{inst_fullcat}] should be equal to the set of instrument names in the dataset_database for {inst_fullcat}. "
                                 f"Got set(instmoddef_var[inst_fullcat].keys())={set(instmoddef_var[inst_fullcat].keys())} "
                                 f"while set(self.dataset_db.get_instnames(inst_fullcat=inst_fullcat))={set(self.dataset_db.get_instnames(inst_fullcat=inst_fullcat))}"
                                 )
            for inst_name in instmoddef_var[inst_fullcat]:
                if not(isinstance(instmoddef_var[inst_fullcat][inst_name], dict)):
                    raise TypeError(f"d_inst_model_def[{inst_fullcat}][{inst_name}] should be a dict, got {type(instmoddef_var[inst_fullcat][inst_name])}")
                if not(set(instmoddef_var[inst_fullcat][inst_name].keys()) == set(self.dataset_db.get_datasetnbs(inst_fullcat=inst_fullcat, inst_name=inst_name))):
                    raise ValueError(f"The set of dataset numbers in d_inst_model_def[{inst_fullcat}][{inst_name}] should be equal to the set of dataset numbers in the dataset_database for {inst_fullcat} and {inst_name}. "
                                     f"Got set(instmoddef_var[inst_fullcat][inst_name].keys()={set(instmoddef_var[inst_fullcat][inst_name].keys())} "
                                     f"while set(self.dataset_db.get_datasetnbs(inst_fullcat=inst_fullcat, inst_name=inst_name))={set(self.dataset_db.get_datasetnbs(inst_fullcat=inst_fullcat, inst_name=inst_name))}"
                                     )
                for dst_nb in instmoddef_var[inst_fullcat][inst_name]:
                    assert isinstance(instmoddef_var[inst_fullcat][inst_name][dst_nb], str)
        # Load it
        l_inst_model_shortname = []
        l_dataset_fullname = []
        for dataset in self.dataset_db.get_datasets(inst_name=None, inst_fullcat=None, sortby_instcat=False,
                                                    sortby_instname=False, sortby_nb=False):
            dataset_name = manager_inst_dst.dataset_name_from_file_name(dataset.filename)
            l_dataset_fullname.append(dataset_name)
            # Extract, instrument category, instrument name, ... from the dataset filename
            dataset_info = manager_inst_dst.interpret_data_filename(dataset.filename)
            inst_fullcat = dataset_info["inst_fullcat"]
            inst_name = dataset_info["inst_name"]
            dst_nb = dataset_info["number"]
            l_inst_model_shortname.append(instmoddef_var[inst_fullcat][inst_name][str(dst_nb)])
        return Instmodel4Dataset(list_datasetnames=l_dataset_fullname, list_instmodels=l_inst_model_shortname, lock=self.get_dataset_Lock_instance())
    
    # Methods for the model category definition part of the config file
    ###################################################################
    def __add_default_config_modelcategory(self, file):
        """Add the default config for the parametrisation specific to the model category in the configuration file.

        This function is stored in Posterior.get_function_config and used by Posterior._load_config

        # This function needs to be overloaded in the Model subclass if you want to add more variables
        """
        file.write("\n####################################\n## Model category definition\n####################################\n"
                   f"# Define the model category and the parameters of the model that are specfic to the model category.\n"
                   f"\n# Available model categories are {self.__model_classes}\n"
                   )
        file.write("model_category = 'GravitionalGroups'\n")          
        # This function needs to be overloaded in the Model subclasses that requierts parameterisation specific to the model category

    def __config_var_exist_modelcategory(self, dico_config_file):
        """Check if the variable(s) required for the parametrisation specific to the model category are defined in the configuration file.

        This function is stored Posterior.get_function_config and used by Posterior._load_config

        # This function needs to be overloaded in the Model subclass if you want to add more variables
        """
        return 'model_category' in dico_config_file
    
    def __load_config_var_content_modelcategory(self, dico_config_file, **kwargs):
        """Check if the variable(s) required for the parametrisation specific to the model category are defined in the configuration file.

        This function is stored Posterior.get_function_config and used by Posterior._load_config

        # This function needs to be overloaded in the Model subclass if you want to add more variables
        """
        Model_Class = self._get_ModelClass(model_category=dico_config_file['model_category'])
        self.__model = Model_Class(name=self.get_name(), lock=self.get_dataset_Lock_instance(), instmodel4dataset=kwargs["instmodel4dataset"],
                                   run_folder=self.run_folder, config_file=self.config_file)

    # Other methods and properties
    ##############################
    def _get_function_config(self, function_type, config2load):
        if function_type == 'add_default_config':
            if config2load == 'objectnameNfolders':
                return self.__add_default_config_var_objectnameNfolders
            elif config2load == 'datasets':
                return self.__add_default_config_var_datasets
            elif config2load == 'instmoddef':
                return self.__add_default_config_var_instmoddef
            elif config2load == 'modelcatdef':
                return self.__add_default_config_modelcategory
        elif function_type == 'check_config_exists':
            if config2load == 'objectnameNfolders':
                return self.__config_var_exist_objectnameNfolders
            elif config2load == 'datasets':
                return self.__config_var_exist_datasets
            elif config2load == 'instmoddef':
                return self.__config_var_exist_instmoddef
            elif config2load == 'modelcatdef':
                return self.__config_var_exist_modelcategory
        elif function_type == 'load_config_content':
            if config2load == 'objectnameNfolders':
                return self.__load_config_var_content_objectnameNfolders
            elif config2load == 'datasets':
                return self.__load_config_var_content_datasets
            elif config2load == 'instmoddef':
                return self.__load_config_var_content_instmoddef
            elif config2load == 'modelcatdef':
                return self.__load_config_var_content_modelcategory
        raise ValueError(f"Either the function_type (you provided {function_type}) or the config2load (you provided {config2load}) is invalid")
    
    def _get_ModelClass(self, model_category):
        """Set of model categories available.
        """
        for Model_Class in self.__model_classes:
            if Model_Class.category == model_category:
                return Model_Class
        raise ValueError(f"There is no Core_Model Subclass corresponding to the model category"
                         f" {model_category} provided.")
            

    ####################################
    ## Convenience function for the user
    ####################################

    @property
    def object_name(self):
        """Return the name of the object studied."""
        return self.get_name()

    @property
    def possible_model_categories(self):
        """Set of model categories available.
        """
        return set([Model_Class.category for Model_Class in self.__model_classes])
    
    @property
    def model(self):
        """Return the model."""
        return self.__model

    def _lock(self):
        """Lock the dataset_db and update instmodel4dataset attributes.
        """
        list_datasetnames = self.dataset_db.get_datasetnames()
        # update datasets in instmodel4dataset attribute in model.
        self.instmodel4dataset.update(list_datasetnames)
        # update datasets in datasim_db.
        self.datasimulators.update_datasets()
        # update datasets in lnprior_db.
        self.lnpriors.update_datasets()
        # update datasets in lnlike_db.
        self.lnlikelihoods.update_datasets()
        # update datasets in lnpost_db.
        self.lnposteriors.update_datasets()
        # Lock everything
        super(Posterior, self).dataset_lock()  # 7.

    def _unlock(self):
        """Unlock the dataset_db."""
        super(Posterior, self).unlock()

    @property
    def islocked_dataset_db(self):
        """True if dataset_db is frozen."""
        return self.dataset_db.locked

    def rm_model(self):
        """Remove a model."""
        self.__model = None
        self.dataset_db.unlock()

    @property
    def isdefined_model(self):
        """True if a model is defined."""
        return self.model is not None

    @property
    def lnpriors(self):
        """Lnprior database."""
        return self.__lnprior_db

    def create_individal_lnpriors(self):
        """Get individual lnpriors from the model and store them into lnpriors."""
        if self.islocked_dataset_db:
            self.lnpriors.individual = self.model.create_individual_lnpriors()
        else:
            raise AssertionError(self.msg_err_datasetdb_notlocked)

    def create_lnpriors(self):
        """Get joint lnpriors from the model and store them into lnpriors."""
        if self.islocked_dataset_db:
            self.__lnprior_db = DatabaseFunc(object_stored="prior", database_name=self.object_name,
                                             instmodel4dataset=self.model.instmodel4dataset,
                                             instordered=False, use_samelock=self.samelock,
                                             lock_dataset=self.get_dataset_Lock_instance(),
                                             lock_database=self.get_database_Lock_instance())
            if not(hasattr(self.lnpriors, "individual")):
                logger.info("Creating individual lnpriors")
                self.create_individal_lnpriors()
            logger.info("Creating lnpriors for all entry in self.lnpriors.instrument_db")
            (self.lnpriors.instrument_db.
             update(self.model.create_lnpriors(lnlike_db=self.lnlikelihoods.instrument_db,
                                               individual_priors=self.lnpriors.individual)))
            logger.info("Creating lnpriors for all entry in self.lnpriors.dataset_db")
            (self.lnpriors.dataset_db.
             update(self.model.
                    create_lnpriors_perdataset(individual_priors=self.lnpriors.individual,
                                               lnlike_db_dtst=self.lnlikelihoods.dataset_db)))
        else:
            raise AssertionError(self.msg_err_datasetdb_notlocked)

    @property
    def datasimulators(self):
        """Datasimulator database."""
        return self.__datasim_db

    def create_datasimulators(self):
        """Get datasimulators from the model and store them into datasimulators."""
        if self.islocked_dataset_db:
            self.__datasim_db = DatabaseFunc(object_stored="datasimulator",
                                             instmodel4dataset=self.model.instmodel4dataset,
                                             database_name=self.object_name, instordered=False,
                                             use_samelock=self.samelock,
                                             lock_dataset=self.get_dataset_Lock_instance(),
                                             lock_database=self.get_database_Lock_instance())
            self.datasimulators.instrument_db.update(self.model.create_datasimulators(dataset_db=self.dataset_db))  # self.model.create_datasimulators is defined in Datasimulator
            (self.datasimulators.dataset_db.
             update(self.model.create_datasimulators_perdataset(dataset_db=self.dataset_db)))
            (self.datasimulators.dataset_db
             [alldtst_key]) = (self.model.
                               create_datasimulator_alldatasets(dataset_db=self.dataset_db))
        else:
            raise AssertionError(self.msg_err_datasetdb_notlocked)

    @property
    def lnlikelihoods(self):
        """Return the current content lnprior database."""
        return self.__lnlike_db

    def create_lnlikelihoods(self):
        """Get lnlikes from the model and store them into lnlikelihoods."""
        if self.islocked_dataset_db:
            self.__lnlike_db = DatabaseFunc(object_stored="likelihood", 
                                            instmodel4dataset=self.model.instmodel4dataset,
                                            database_name=self.object_name, instordered=False, 
                                            use_samelock=self.samelock,
                                            lock_dataset=self.get_dataset_Lock_instance(),
                                            lock_database=self.get_database_Lock_instance())
            # Since for now I cannot produce lnlike for datasim that doesn't include the dataset
            # kwargs, I cannot fill the instrument_db in self.likelihoods
            # datasim_db = self.datasimulators.instrument_db
            # db_lnlike = self.model.create_lnlikelihoods(datasim_inst_db=datasim_db)
            # self.lnlikelihoods.instrument_db.update(db_lnlike)

            # Create the lnlikelihood function for each dataset. This in uses all the datasets in
            # datasimulators.dataset_db, it includes the "all" dataset which includes all the datasets.
            db_lnlike, db_decorr_like = self.model.create_lnlikelihoods_perdataset(datasim_db_dtset=(self.datasimulators.dataset_db), dataset_db=self.dataset_db)
            self.lnlikelihoods.dataset_db.update(db_lnlike)  # create_lnlikelihoods_perdataset is defined in LikelihoodCreator
            self.datasimulators.dataset_db.unlock()
            for dataset_name, decorr_funcs in db_decorr_like.items():
                for func_shortname in decorr_funcs.keys():
                    self.datasimulators.dataset_db[f"{dataset_name}_{func_shortname}_like"] = decorr_funcs[func_shortname]
            self.datasimulators.dataset_db.lock()
        else:
            raise AssertionError(self.msg_err_datasetdb_notlocked)

    def compute_model(self, tsim, dataset_name, param, l_param_name, key_obj=None, datasim_kwargs=None,
                      supersamp=1, exptime=30 / (24 * 60), include_gp=False,
                      split_GP_computation: int | None = None):
        """Compute one dataset's model or GP contribution for display.

        Parameters
        ----------
        tsim : ndarray of shape (n_times,)
            Prediction times in days. GP prediction requires sorted times.
        dataset_name : str
            Name of the dataset whose model or GP is requested.
        param : ndarray of shape (n_parameters,)
            Parameter values in the units of the configured model.
        l_param_name : list of str
            Names in the same order as ``param``.
        key_obj : str or None, optional
            Model component to evaluate. None selects the whole deterministic
            model. Use ``"GP"`` to request the GP contribution.
        datasim_kwargs : dict or None, optional
            Additional arguments for the deterministic simulator.
        supersamp : int, optional
            Number of sub-exposure samples per prediction time.
        exptime : float, optional
            Exposure time in days used for supersampling.
        include_gp : bool, optional
            Legacy plotting argument. ``key_obj`` selects the output.
        split_GP_computation : int or None, optional
            None (the default) evaluates the GP grid in one batch. A positive
            integer caps the number of prediction samples per batch after any
            supersampling. Each batch conditions on the full configured GP group.

        Returns
        -------
        model, model_err : ndarray or None
            Each array has shape (n_times,) and is in the dataset's observable
            units. For a GP these are the mean and marginal standard deviation.
            An empty GP grid yields two empty arrays. The deterministic model
            has no error array. Unavailable components return two None values.

        Raises
        ------
        ValueError
            If the GP grid is unsorted or the GP batch size is neither None nor
            a positive integer. Explicit zero and booleans are invalid.
        """
        # Supersample the time if needed
        # print(f"key_obj: {key_obj}")
        # print(f"tsim[1] - tsim[0]: {tsim[1] - tsim[0]}")
        if key_obj == "GP":
            if any(diff(tsim) < 0.0):
                raise ValueError("tsim is not sorted !")
        # import pdb; pdb.set_trace()
        if supersamp > 1:
            t_model = get_time_supersampled(tsim, supersamp, exptime)
            # if Delta_tsim < exptime, t_model will not be an order vector anymore and that can cause problem down the line
            idx_sort_t_model = argsort(t_model)
            t_model = t_model[idx_sort_t_model]
        else:
            t_model = tsim

        # If datasim_kwargs is None affect an empty dict and no additional arguments will be passed to
        # the datasim function
        if datasim_kwargs is None:
            datasim_kwargs = {}

        # Get the datasimulator corresponding to the dataset
        if key_obj is None:
            key_obj = self.model.key_whole

        instmod_fullname = self.model.get_instmod_fullname(dataset_name=dataset_name)

        if key_obj in self.datasimulators.instrument_db[instmod_fullname]:
            datasim_docfunc = self.datasimulators.instrument_db[instmod_fullname][key_obj]

            # Compute the model values for each time
            idx_param_datasim = []
            datasim_function = datasim_docfunc.function
            datasim_paramnames = datasim_docfunc.param_model_names_list
            for par in datasim_paramnames:
                idx_param_datasim.append(l_param_name.index(par))
            if datasim_docfunc.multi_dataset:
                if l_time_vec in datasim_docfunc.mand_kwargs_list:
                    mand_kwargs = {l_time_vec: [t_model for dst in datasim_docfunc.dataset_names_list]}
                else:
                    mand_kwargs = {}
            else:
                if time_vec in datasim_docfunc.mand_kwargs_list:
                    mand_kwargs = {time_vec: t_model}
                else:
                    mand_kwargs = {}            
            model = datasim_function(param[idx_param_datasim], **mand_kwargs, **datasim_kwargs)
            if datasim_docfunc.multi_output:
                model = model[datasim_docfunc.dataset_names_list.index(dataset_name)]
            
            if not(any([time_arg in datasim_docfunc.mand_kwargs_list for time_arg in [time_vec, l_time_vec]])):
                model = model * ones_like(t_model)

            # Model errors: at the moment in this if there is no model errors
            model_err = None

            # De-supersamp the model if needed.
            if supersamp > 1:
                idx_desort_t_model = argsort(idx_sort_t_model)
                model = model[idx_desort_t_model]
                model = average_supersampled_values(model, supersamp)

        elif key_obj == "GP":
            # Get the noise model subclass associated with the dataset
            inst_mod_obj = self.model.instruments[instmod_fullname]
            noise_model = self.model.get_noise_model(noise_cat=inst_mod_obj.noise_model_category)

            # Compute GP contribution if needed.
            if noise_model.has_GP:
                if split_GP_computation is not None and (
                    isinstance(split_GP_computation, bool)
                    or not isinstance(split_GP_computation, Integral)
                    or split_GP_computation <= 0
                ):
                    raise ValueError("split_GP_computation must be None or a positive integer.")

                GP_config, GP_name = noise_model.get_GP_model(inst_model_fullname=instmod_fullname)
                # Get the list of datasets using the same GP kernel
                l_dataset_sameGP = noise_model.get_l_datasetname_4_GP_name(GP_name=GP_name)  # Defined in Sub_class of Core_Noise_Model
                # Create the datasimulator for these datasets which we will need to create the GP simulatiop.
                # For that you need the list of dataset_object
                # At the same time we will get the corresponding list of instrument objects required by for the gp simulator creation
                l_dataset_obj = []
                l_instmod_obj = []
                for dataset_name_ii in l_dataset_sameGP:
                    l_dataset_obj.append(self.dataset_db[dataset_name_ii])
                    l_instmod_obj.append(self.model.get_instmod(dataset_name_ii))  # Define in Instmodel4DatasetAttr
                model_allsameGPkernel = self.model.create_datasimulator_4_ldataset(l_dataset_obj=l_dataset_obj, dataset_db=self.dataset_db)[self.model.key_whole]

                # Create the gp_simulator function
                # For that I need the list of the parameter full names for the datasimulator
                l_datasim_param_fullname = model_allsameGPkernel.param_model_names_list
                gp_simulator, datasets_kwargs, l_gp_sim_param_full_name = noise_model._get_prefilledgpsim(l_instmod_obj=l_instmod_obj, l_dataset_obj=l_dataset_obj)

                # Compute the simulated data
                # For that I need the list of the indexes of the datasimulator parameter in the provided list pf parameters
                l_idx_param_datasim = []
                for param_fullname_ii in l_datasim_param_fullname:
                    l_idx_param_datasim.append(l_param_name.index(param_fullname_ii))
                sim_data = model_allsameGPkernel(param[l_idx_param_datasim])

                # Perform the likelihood decorrelation if needed
                for ii, dataset_name_ii in enumerate(l_dataset_sameGP):
                    if f"{dataset_name_ii}_decorr_like" in self.datasimulators.dataset_db:
                        datasim_docfunc_decorr_like = self.datasimulators.dataset_db[f"{dataset_name_ii}_decorr_like"]
                        p_vect = []
                        for param_decorr in datasim_docfunc_decorr_like.param_model_names_list:
                            p_vect.append(param[l_param_name.index(param_decorr)])
                        sim_data[ii] += datasim_docfunc_decorr_like.function(array(p_vect))

                # Compute the GP prediction
                l_idx_param_gpsim = []
                for param_fullname_ii in l_gp_sim_param_full_name:
                    l_idx_param_gpsim.append(l_param_name.index(param_fullname_ii))
                if split_GP_computation is None or len(t_model) == 0:
                    prediction_batches = [t_model]
                else:
                    batch_size = int(split_GP_computation)
                    prediction_batches = [
                        t_model[start:start + batch_size]
                        for start in range(0, len(t_model), batch_size)
                    ]
                gp_pred = []
                gp_pred_var = []
                logger.debug(f"GP prediction batch sizes: {[len(batch) for batch in prediction_batches]}")
                for ii, prediction_times in enumerate(prediction_batches, start=1):
                    logger.debug(f"Start computation GP for split {ii}/{len(prediction_batches)}")
                    gp_pred_i, gp_pred_var_i = gp_simulator(p_vect=param[l_idx_param_gpsim], sim_data=sim_data,
                                                            l_datakwargs=datasets_kwargs, tsim=prediction_times)
                    gp_pred.append(gp_pred_i)
                    gp_pred_var.append(gp_pred_var_i)
                    logger.debug(f"Done computation GP for split {ii}/{len(prediction_batches)}")
                gp_pred = concatenate(gp_pred)
                gp_pred_var = concatenate(gp_pred_var)
                if supersamp > 1:
                    idx_desort_t_model = argsort(idx_sort_t_model)
                    gp_pred = gp_pred[idx_desort_t_model]
                    gp_pred_var = gp_pred_var[idx_desort_t_model]
                    gp_pred = average_supersampled_values(gp_pred, supersamp)
                    gp_pred_var = average_supersampled_values(gp_pred_var, supersamp)
                model = gp_pred
                model_err = sqrt(gp_pred_var)
            else:
                logger.warning(f"The noise model ({noise_model}) used for dataset {dataset_name} doesn't use a GP.")
                model = model_err = None

        else:
            logger.warning(f"{key_obj} doesn't exists in datasimulators.instrument_db and is not GP.")
            model = model_err = None
        return model, model_err

    @property
    def lnposteriors(self):
        """Return the current content lnprior database."""
        return self.__lnpost_db

    def create_lnposteriors(self, with_blobs:bool=False):
        """Get lnposts from the model and store them into lnposteriors.
        
        Arguments
        ---------
        with_blobs : Bool
            If True, the lnposterior function will return the blobs (lnlike and lnprior values).
        """
        if self.islocked_dataset_db:
            self.__lnpost_db = DatabaseFunc(object_stored="posterior", database_name=self.object_name,
                                        instmodel4dataset=self.model.instmodel4dataset,
                                        instordered=False, use_samelock=self.samelock,
                                        lock_dataset=self.get_dataset_Lock_instance(),
                                        lock_database=self.get_database_Lock_instance())
            (self.lnposteriors.instrument_db.
             update(self._create_lnposteriors(lnlike_db=self.lnlikelihoods.instrument_db,
                                              lnprior_db=self.lnpriors.instrument_db, with_blobs=with_blobs)))
            (self.lnposteriors.dataset_db.
             update(self.
                    create_lnposteriors_perdataset(lnprior_db_dtset=self.lnpriors.dataset_db,
                                                   lnlike_db_dtset=self.lnlikelihoods.dataset_db, with_blobs=with_blobs)))
        else:
            raise AssertionError(self.msg_err_datasetdb_notlocked)

    def _create_lnposterior(self, lnlike_func, lnprior_func, with_blobs:bool=False):
        """Return the log posterior function.
        
        Arguments
        ---------
        with_blobs : Bool
            If True, the lnposterior function will return the blobs (lnlike and lnprior values).
        """
        arg_list = lnlike_func.arg_list.copy()

        if with_blobs:
            def lnpost(p, data, data_err, **kwarg_data):
                lnprior_val = lnprior_func.function(p)
                if not isfinite(lnprior_val):
                    return -inf, None, None
                lnlike_val = lnlike_func.function(p, data, data_err, **kwarg_data)
                return lnlike_val + lnprior_val, lnlike_val, lnprior_val
        else:
            def lnpost(p, data, data_err, **kwarg_data):
                lnprior_val = lnprior_func.function(p)
                if not isfinite(lnprior_val):
                    return -inf
                return lnlike_func.function(p, data, data_err, **kwarg_data) + lnprior_val

        return DocFunction(function=lnpost, arg_list=arg_list)

    def _create_lnposteriors(self, lnlike_db, lnprior_db, affectinstmodel4dataset=False, with_blobs:bool=False,
                            lock_db=False):
        """Return the posterior for each instrument model used.
        
        Arguments
        ---------
        with_blobs : Bool
            If True, the lnposterior function will return the blobs (lnlike and lnprior values).
        """
        if affectinstmodel4dataset:
            instmodel4dataset = self.instmodel4dataset.copy()
        else:
            instmodel4dataset = None
        db = DatabaseInstLvlDataset(object_stored="posterior", database_name=self.object_name,
                                    instmodel4dataset=instmodel4dataset, ordered=False)
        db.database_unlock()
        # if lnlike_db is None:
        #     lnlike_db = self.model.create_lnlikelihoods(datasim_db=datasim_db,
        #                                                 category="wo jitter")
        for inst_cat in lnlike_db:
            for inst_name in lnlike_db[inst_cat]:
                for inst_model in lnlike_db[inst_cat][inst_name]:
                    db[inst_cat][inst_name][inst_model] = {}
                    for obj in lnlike_db[inst_cat][inst_name][inst_model]:
                        lnlike = lnlike_db[inst_cat][inst_name][inst_model][obj]
                        lnprior = lnprior_db[inst_cat][inst_name][inst_model][obj]
                        lnpost = self._create_lnposterior(lnlike_func=lnlike, lnprior_func=lnprior, with_blobs=with_blobs)
                        db[inst_cat][inst_name][inst_model][obj] = lnpost
        if lock_db:
            db.lock()
        return db

    def create_lnposteriors_perdataset(self, lnprior_db_dtset, lnlike_db_dtset, with_blobs:bool=False):
        """Create the log likelihood function with the data hardcoded."""
        db = {}
        for dataset_name in lnprior_db_dtset:
            if lnprior_db_dtset[dataset_name] is None:
                logger.warning(f"Posterior for dataset {dataset_name} could not be created because lnprior is not available.")
                continue
            lnprior_func = lnprior_db_dtset[dataset_name].function
            if lnlike_db_dtset[dataset_name] is None:
                logger.warning(f"Posterior for dataset {dataset_name} could not be created because lnplikelihood is not available.")
                continue
            lnlike_docfunc = lnlike_db_dtset[dataset_name]

            def lnpost_withdataset_creator(prior_func, like_func, with_blobs=False):
                if with_blobs:
                    def lnpost_withdataset(p_vect, *args, **kwargs):
                        lnprior_val = prior_func(p_vect)
                        # logger.debug("lnprior: {}".format(lnprior_val))
                        if not isfinite(lnprior_val):
                            return -inf, None, None
                        else:
                            lnlike_val = like_func(p_vect, *args, **kwargs)
                            if not isfinite(lnlike_val):
                                logger.error("lnlike: {}".format(lnlike_val))
                                logger.error(f"params lnpost ({len(p_vect)}): {p_vect}")
                                if isnan(lnlike_val):
                                    lnlike_val = -inf
                            return lnlike_val + lnprior_val, lnlike_val, lnprior_val
                else:
                    def lnpost_withdataset(p_vect, *args, **kwargs):
                        lnprior_val = prior_func(p_vect)
                        # logger.debug("lnprior: {}".format(lnprior_val))
                        if not isfinite(lnprior_val):
                            return -inf
                        else:
                            lnlike_val = like_func(p_vect, *args, **kwargs)
                            if not isfinite(lnlike_val):
                                logger.error("lnlike: {}".format(lnlike_val))
                                logger.error(f"params lnpost ({len(p_vect)}): {p_vect}")
                                if isnan(lnlike_val):
                                    lnlike_val = -inf
                            return lnlike_val + lnprior_val
                return lnpost_withdataset

            mand_kwargs_list = copy(lnlike_docfunc.mand_kwargs_list)
            if par_vec_name in mand_kwargs_list:
                mand_kwargs_list.remove(par_vec_name)
            db[dataset_name] = LikelihoodPosteriorDocFunc(function=lnpost_withdataset_creator(prior_func=lnprior_func, like_func=lnlike_docfunc.function, with_blobs=with_blobs),
                                                          param_model_names_list=lnlike_docfunc.param_model_names_list,
                                                          params_model_vect_name=par_vec_name,
                                                          inst_cats_list=lnlike_docfunc.inst_cats_list,
                                                          inst_model_fullnames_list=lnlike_docfunc.inst_model_fullnames_list,
                                                          dataset_names_list=lnlike_docfunc.dataset_names_list,
                                                          noisemodel_names_list=lnlike_docfunc.noisemodel_names_list,
                                                          include_dataset_kwarg=lnlike_docfunc.include_dataset_kwarg,
                                                          mand_kwargs_list=mand_kwargs_list,
                                                          opt_kwargs_dict=lnlike_docfunc.opt_kwargs_dict
                                                          )

        return db
    
    def create_allfunctions(self, with_blobs:bool=False):
        """Get the datasimulators, lnlikelihoods, lnpriors and lnposteriors.

        Arguments
        ---------
        with_blobs : Bool
            If True, the lnposterior function will return the blobs (lnlike and lnprior values).
        """
        logger.info("Create datasimulator functions")
        self.create_datasimulators()

        logger.info("Create likelihood functions")
        self.create_lnlikelihoods()

        logger.info("Create prior functions")
        self.create_lnpriors()

        logger.info("Create posterior functions")
        self.create_lnposteriors(with_blobs=with_blobs)

    _extension_postinstance = "_posterior_instance.pk"

    def save_post_instance(self, pickle_folder=".", pickle_filename=None):
        """Save the instance (the constituent of the instance) into a pickle file.

        :param str pickle_folder: path to the folder containing the pickle file.
        :param str pickle_filename: Name of the posterior instance pickle file
        """
        # strcture to store the informations about the Posterior instance
        dico = {}
        dico["object_name"] = self.object_name
        dico["data_folder"] = self.dataset_db.data_folder
        dico["run_folder"] = self.get_run_folder()
        dico["dataset_file"] = self.datasetsfile_db.datasetsfile_path
        dico["model_category"] = self.model.category
        dico["model_kwargs"] = self.model.init_kwargs
        dico["model_auto_init_kwargs"] = self.model.automatic_init_kwargs

        # Save it to a pickle
        if pickle_filename is None:
            pickle_filename = "{}{}".format(self.object_name, self._extension_postinstance)
        with open(join(pickle_folder, pickle_filename), "wb") as fpostinst:
            dump(dico, fpostinst)

    # def init_from_pickle(self, pickle_folder=".", pickle_filename=None, data_folder=None, run_folder=None):
    #     """Initialize the instance from the post_instance pickle file produced with save_post_instance.

    #     :param str pickle_folder: path to the folder containing the pickle file.
    #     :param str pickle_filename: Name of the posterior instance pickle file
    #     """
    #     # load the dictionary
    #     if pickle_filename is None:
    #         pickle_filename = "{}{}".format(self.object_name, self._extension_postinstance)
    #     with open(join(pickle_folder, pickle_filename), "rb") as fdico:
    #         dico = load(fdico)
    #     # define data and run folder
    #     if data_folder is None:
    #         data_folder = dico["data_folder"]
    #     if run_folder is None:
    #         run_folder = dico["run_folder"]
    #     self.dataset_db.data_folder = data_folder
    #     self.set_run_folder(run_folder=run_folder)
    #     # load datasetfile
    #     self.load_datasetsfile(dico["dataset_file"])
    #     # define model
    #     # Temporary fix for define_model not taking transit_model and rv_model as argument anymore.
    #     # transit_model = dico["model_kwargs"].pop("transit_model", None)  # For compatibility with previsous version
    #     # rv_model = dico["model_kwargs"].pop("rv_model", None)  # For compatibility with previsous version
    #     self.define_model(category=dico["model_category"], name=dico["object_name"],
    #                       **dico["model_kwargs"])
    #     # Automatic model_init: Set parameterisation, set param_file and inst_cat_param_file and load them
    #     self.model.automatic_model_initialisation(**dico["model_auto_init_kwargs"])
    #     self.get_datasimulators()
    #     self.get_lnlikelihoods()
    #     self.get_individal_lnpriors()
    #     self.get_lnpriors()
    #     self.get_lnposteriors()

    # Code to add all datasets in a folder
    # # Examine data folder to look for available datasets
    # folder_content = os.listdir(folder)
    # logger.info("List the content of {}:\n{}".format(folder, folder_content))
    # for content in folder_content:
    # if not(os.path.isfile(os.path.join(folder, content))):
    #     logger.info("Content is not a file and is ignored: {}".format(content))
    # else:
    #     try:
    #         # Check if filename is in the list of datasets specified by the datasets_files
    #         if l_input_files_provided:
    #             if content not in l_files:
    #                 logger.info("Content ignored because not in the datasets files: {}"
    #                             "".format(content))
    #                 continue
    #         filename_info = interpret_data_filename(content)
    #         # Check if filename is compatible with file name convention
    #         if filename_info is None:
    #             continue
    #         # Check if the target associated with the file is the good one
    #         if filename_info["target"] != self.target_name:
    #             logger.warning("Content target is not the provided target "
    #                            "and is ignored: {}".format(content))
    #             continue
    #         # Build a dataset (RV, LightCurve, ...) instance and store in datasets
    #         # dictionnaries
    #         key = build_dataset_key(filename_info["instrument"],
    #                                 number=filename_info["number"])
    #         inst_type = filename_info["type"]
    #         if inst_type == "LC":
    #             self.lc_datasets[key] = LightCurve(content, data_folder=folder)
    #             logger.info("Content accepted as LC datasets files and as been loaded: {}\n"
    #                         "".format(content))
    #         elif inst_type == "RV":
    #             self.rv_datasets[key] = RV(content, data_folder=folder)
    #             logger.info("Content accepted as RV datasets files and as been loaded: {}\n"
    #                         "".format(content))
    #         elif inst_type == "SED":
    #             logger.warning("Data file type SED not implemented yet.")
    #             continue
    #         # Build an instrument instance (if needed) and store in isntruments
    #         # dictionnaries
    #         inst_name = filename_info["instrument"]
    #         inst_exist, _ = self.isin_instruments(inst_name)
    #         logger.info("Instrument {} exists already: {}".format(inst_name, inst_exist))
    #         if not inst_exist:
    #             if inst_type == "LC":
    #                 self.lc_instruments[inst_name] = Instrument(inst_name, inst_type)
    #             elif inst_type == "RV":
    #                 self.rv_instruments[inst_name] = Instrument(inst_name, inst_type)
    #     except:
    #         raise}

    # Possible function to interact with datasets.
    # def get_LC_dataset_keys(self):
    #     """Return the list of light-curve dataset_key available."""
    #     return list(self.lc_datasets.keys())
    #
    # def get_RV_dataset_keys(self):
    #     """Return the list of radial velocity dataset_key available."""
    #     return list(self.rv_datasets.keys())
    #
    # def get_dataset_keys(self):
    #     """Return a dictionnary with the lists of LC, RV (and SED) dataset_key available."""
    #     return {"LC": self.get_LC_dataset_keys(),
    #             "RV": self.get_RV_dataset_keys()}
    #
    # def get_LC_instrument_keys(self):
    #     """Return the list of light-curve instruments available."""
    #     return list(self.lc_instruments.keys())
    #
    # def get_RV_instrument_keys(self):
    #     """Return the list of radial velocity instruments available."""
    #     return list(self.rv_instruments.keys())
    #
    # def get_instrument_keys(self):
    #     """Return a dictionnary with the lists of LC, RV (and SED) isntrument_key available."""
    #     return {"LC": self.get_LC_instrument_keys(),
    #             "RV": self.get_RV_instrument_keys()}
    #
    # def get_LC_dataset_keys_perinstrument(self):
    #     """Return a dictionnary with the lists of LC dataset_key per isntrument."""
    #     lc_keys = self.get_LC_dataset_keys()
    #     result = {}
    #     for key in lc_keys:
    #         key_info = interpret_dataset_key(key)
    #         if key_info["instrument"] in result.keys():
    #             result[key_info["instrument"]].append(key)
    #         else:
    #             result[key_info["instrument"]] = [key]
    #
    # def get_RV_dataset_keys_perinstrument(self):
    #     """Return a dictionnary with the lists of LC dataset_key per isntrument."""
    #     rv_keys = self.get_RV_dataset_keys()
    #     result = {}
    #     for key in rv_keys:
    #         key_info = interpret_dataset_key(key)
    #         if key_info["instrument"] in result.keys():
    #             result[key_info["instrument"]].append(key)
    #         else:
    #             result[key_info["instrument"]] = [key]
    #
    # def isin_LC_datasets(self, key):
    #     """Indicate if the LC dataset designed by key is exisiting and loaded."""
    #     return key in self.lc_datasets
    #
    # def isin_RV_datasets(self, key):
    #     """Indicate if the RV dataset designed by key is exisiting and loaded."""
    #     return key in self.rv_datasets
    #
    # def isin_datasets(self, key):
    #     """Indicate if the dataset designed by key is exisiting and loaded and if yes
    #     which type."""
    #     if self.isin_LC_datasets(key):
    #         return True, "LC"
    #     elif self.isin_RV_datasets(key):
    #         return True, "RV"
    #     else:
    #         return False, None
    #
    # def isin_LC_instruments(self, key):
    #     """Indicate if the LC instrument designed by key is exisiting."""
    #     return key in self.lc_instruments
    #
    # def isin_RV_instruments(self, key):
    #     """Indicate if the RV instrument designed by key is exisiting."""
    #     return key in self.rv_instruments
    #
    # def isin_instruments(self, key):
    #     """Indicate if the instrument designed by key is exisiting and if yes which type."""
    #     if self.isin_LC_instruments(key):
    #         return True, "LC"
    #     elif self.isin_RV_instruments(key):
    #         return True, "RV"
    #     else:
    #         return False, None
