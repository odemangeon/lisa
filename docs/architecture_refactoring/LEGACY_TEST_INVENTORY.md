# R04a legacy test inventory

The scientific reference is dc87843. This assessment used the qualified R01 environment and the historical tests as of R04. [Raw discovery, module outcomes, tracebacks, and versions](../../tests/architecture_refactoring/legacy_inventory.json)

| Count | Result |
| --- | ---: |
| Historical test modules | 29 |
| Declared historical cases | 82 |
| Importable modules / discovered real cases | 21 / 58 |
| Cases attempted by unittest | 58 |
| Cases entering the test body | 48 |
| Pass / assertion failure / unexpected error | 23 / 6 / 29 |
| Unavailable before execution due to module imports | 24 in 8 modules |
| Attempted but blocked by missing extra dependency in setup | 5, included in the 29 errors |
| Skips / timeouts | 0 / 0 |

Unittest reports 66 slots because it adds eight synthetic import-error placeholders to the 58 actual cases. Its 37 error slots therefore include those eight placeholders. Isolated runs produce 24 passes, six assertion failures and 28 errors. One dataset-database test passes alone and errors after the category registry tests reset shared state. See KI-14. Ten attempted cases fail in setup before reaching the body, including the five PHOENIX setup errors. A leading failure can mask subsequent API or fixture issues.

## Test-by-test record

Each heading links to its source module. **U** denotes unit-level tests. **I** denotes integration, configuration or scientific workflow checks, including old smoke tests with weak assertions. A case's name describes its intended check unless the module heading supplies broader context. For failed and unavailable cases, the letter in the last column links to the classification and proposed disposition below. The per-case table shows isolated results with the discovery discrepancy called out. Alternatives mentioned there are partial unless explicitly equivalent.

### test_0_source_tools_default_folders_data_run

**U** · Run/Data folder constructor smoke checks. [Module source](../../tests/unit_tests/test_0_source_tools_default_folders_data_run.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_posterior_instance_creation_basic`](../../tests/unit_tests/test_0_source_tools_default_folders_data_run.py#L65) | Error · AttributeError: property 'object_name' of 'TestMethods.setUp.<locals>.ChildRunfolder' object has no setter | [A](#disposition-key) |

### test_1_source_posterior_core_posterior

**U** · Posterior construction. [Module source](../../tests/unit_tests/test_1_source_posterior_core_posterior.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_posterior_instance_creation_basic`](../../tests/unit_tests/test_1_source_posterior_core_posterior.py#L29) | Error · TypeError: Posterior.__init__() got an unexpected keyword argument 'object_name' | [B](#disposition-key) |

### test_2_source_posterior_core_manager_inst_dataset

**U** · Instrument/category and dataset manager registration. [Module source](../../tests/unit_tests/test_2_source_posterior_core_manager_inst_dataset.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_manage_dataset_associated_to_inst_category_database`](../../tests/unit_tests/test_2_source_posterior_core_manager_inst_dataset.py#L36) | Pass | Keep |
| [`test_manage_instrument_instance_associated_to_inst_name_database`](../../tests/unit_tests/test_2_source_posterior_core_manager_inst_dataset.py#L56) | Pass | Keep |
| [`test_manage_default_instrument_instance`](../../tests/unit_tests/test_2_source_posterior_core_manager_inst_dataset.py#L78) | Pass | Keep |

### test_3_source_posterior_exoplanet_indicator

**I** · FWHM indicator setup and properties. [Module source](../../tests/unit_tests/test_3_source_posterior_exoplanet_indicator.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_default_properties`](../../tests/unit_tests/test_3_source_posterior_exoplanet_indicator.py#L49) | Error · TypeError: Posterior.__init__() got an unexpected keyword argument 'object_name' | [B](#disposition-key) |

### test_LC_param_file_decorrelation

**I** · Generate and reload CHEOPS spline decorrelation configuration. [Module source](../../tests/unit_tests/test_LC_param_file_decorrelation.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_get_and_set_decorrelation_likelihood_model_config`](../../tests/unit_tests/test_LC_param_file_decorrelation.py#L83) | Unavailable · ModuleNotFoundError: No module named 'lisa.posterior.core.datasetsfile_db' | [D](#disposition-key) |

### test_planetstarmodel

**I** · Orbital, RadVel, transit, occultation, phase model parametrisation. [Module source](../../tests/unit_tests/test_planetstarmodel.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_orbital_model`](../../tests/unit_tests/test_planetstarmodel.py#L198) | Error · ModuleNotFoundError: No module named 'expecto' | [C](#disposition-key) |
| [`test_keplerian_models`](../../tests/unit_tests/test_planetstarmodel.py#L243) | Error · ModuleNotFoundError: No module named 'expecto' | [C](#disposition-key) |
| [`test_transit_models`](../../tests/unit_tests/test_planetstarmodel.py#L312) | Error · ModuleNotFoundError: No module named 'expecto' | [C](#disposition-key) |
| [`test_occultation_models`](../../tests/unit_tests/test_planetstarmodel.py#L385) | Error · ModuleNotFoundError: No module named 'expecto' | [C](#disposition-key) |
| [`test_phasecurve_models`](../../tests/unit_tests/test_planetstarmodel.py#L464) | Error · ModuleNotFoundError: No module named 'expecto' | [C](#disposition-key) |

### test_secondaryparameters_exop

**I** · Derive secondary chains from a synthetic chain. [Module source](../../tests/unit_tests/test_secondaryparameters_exop.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_get_secondary_chains`](../../tests/unit_tests/test_secondaryparameters_exop.py#L55) | Error · TypeError: Core_Model.__init__() got an unexpected keyword argument 'dataset_db' | [D](#disposition-key) |

### test_source_posterior_core_databasefunc

**U** · Function databases, dataset alias, update and shared locks. [Module source](../../tests/unit_tests/test_source_posterior_core_databasefunc.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_basics_creation_DatabaseInstLvlDataset`](../../tests/unit_tests/test_source_posterior_core_databasefunc.py#L34) | Pass | Keep |
| [`test_DatabaseInstLvlDataset_setgetitem`](../../tests/unit_tests/test_source_posterior_core_databasefunc.py#L37) | Failure · AssertionError: {} != 'bingo' | [G](#disposition-key) |
| [`test_basics_creation_DatabaseFunc`](../../tests/unit_tests/test_source_posterior_core_databasefunc.py#L43) | Pass | Keep |
| [`test_DatabaseFunc_updateinstdb`](../../tests/unit_tests/test_source_posterior_core_databasefunc.py#L46) | Pass | Keep |

### test_source_posterior_core_dataset

**I** · Dataset identity, storage and loading. [Module source](../../tests/unit_tests/test_source_posterior_core_dataset.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_manage_default_instrument_instance`](../../tests/unit_tests/test_source_posterior_core_dataset.py#L33) | Error · AttributeError: module 'lisa.posterior.core.dataset_and_instrument.dataset' has no attribute 'Dataset' | [B](#disposition-key) |

### test_source_posterior_core_datasetinst_datasetdb

**U** · Dataset database indexing and lock behavior. [Module source](../../tests/unit_tests/test_source_posterior_core_datasetinst_datasetdb.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_Nesteddict_defgetitem`](../../tests/unit_tests/test_source_posterior_core_datasetinst_datasetdb.py#L29) | Pass alone. Discovery raises UnboundLocalError in dataset filename validation after registry reset | [K](#disposition-key) |

### test_source_posterior_core_datasetsfile_db

**U** · Historical datasets text-file descriptor reader. [Module source](../../tests/unit_tests/test_source_posterior_core_datasetsfile_db.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_read_datafile`](../../tests/unit_tests/test_source_posterior_core_datasetsfile_db.py#L37) | Unavailable · ModuleNotFoundError: No module named 'lisa.posterior.core.datasetsfile_db' | [E](#disposition-key) |

### test_source_posterior_core_instmodel4dataset

**U** · Dataset-to-instrument-model mapping copy. [Module source](../../tests/unit_tests/test_source_posterior_core_instmodel4dataset.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_copy`](../../tests/unit_tests/test_source_posterior_core_instmodel4dataset.py#L34) | Pass | Keep |

### test_source_posterior_core_instrument

**U** · Instrument and model names and parameter construction. [Module source](../../tests/unit_tests/test_source_posterior_core_instrument.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_instrument_and_default_instrument`](../../tests/unit_tests/test_source_posterior_core_instrument.py#L28) | Failure · AssertionError: 'K2' != <lisa.tools.name.Name object> | [F](#disposition-key) |
| [`test_create_model_instance_without_params`](../../tests/unit_tests/test_source_posterior_core_instrument.py#L33) | Failure · AssertionError: <lisa.tools.name.Name object> != 'default' | [F](#disposition-key) |
| [`test_create_model_instance_with_params`](../../tests/unit_tests/test_source_posterior_core_instrument.py#L40) | Failure · AssertionError: 'LC_K2' != 'K2' | [F](#disposition-key) |

### test_source_posterior_core_likelihood

**I** · Generated Gaussian/jitter likelihood for a synthetic trend. [Module source](../../tests/unit_tests/test_source_posterior_core_likelihood.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_create_lnlikelihood`](../../tests/unit_tests/test_source_posterior_core_likelihood.py#L58) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [D](#disposition-key) |

### test_source_posterior_core_manager_prior

**U** · Prior registry registration, retrieval and reset. [Module source](../../tests/unit_tests/test_source_posterior_core_manager_prior.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_manage_priors_database`](../../tests/unit_tests/test_source_posterior_core_manager_prior.py#L35) | Unavailable · ModuleNotFoundError: No module named 'lisa.posterior.core.prior.manager_prior' | [F](#disposition-key) |

### test_source_posterior_core_model_coremodel

**U** · Core model metadata and container operations. [Module source](../../tests/unit_tests/test_source_posterior_core_model_coremodel.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_basics`](../../tests/unit_tests/test_source_posterior_core_model_coremodel.py#L50) | Error · AttributeError: class 'FakeModel' requires attribute ['instcat_model_classes', 'noise_model_classes', 'has_model_paramfile'] | [F](#disposition-key) |
| [`test_manage_paramcontainers`](../../tests/unit_tests/test_source_posterior_core_model_coremodel.py#L61) | Error · AttributeError: class 'FakeModel' requires attribute ['instcat_model_classes', 'noise_model_classes', 'has_model_paramfile'] | [F](#disposition-key) |

### test_source_posterior_core_model_paramcontainer_database

**U** · Parameter container setup, lookup, removal and instrument models. [Module source](../../tests/unit_tests/test_source_posterior_core_model_paramcontainer_database.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_operations_standardparamcontainers`](../../tests/unit_tests/test_source_posterior_core_model_paramcontainer_database.py#L49) | Failure · AssertionError: Element counts were not equal: | [F](#disposition-key) |
| [`test_operations_instrumentparamcontainers`](../../tests/unit_tests/test_source_posterior_core_model_paramcontainer_database.py#L66) | Error · AttributeError: 'ParamContainerDatabase' object has no attribute 'add_an_instrument_model' | [F](#disposition-key) |

### test_source_posterior_core_posterior

**I** · Posterior paths, dataset ingestion and model operations. [Module source](../../tests/unit_tests/test_source_posterior_core_posterior.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_object_name`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L56) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [A](#disposition-key) |
| [`test_datafolder_isset`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L61) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [A](#disposition-key) |
| [`test_set_custom_datafolder_answer_yes`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L65) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [A](#disposition-key) |
| [`test_set_custom_datafolder_answer_no`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L72) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [A](#disposition-key) |
| [`test_set_custom_datafolder_alreadyexists`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L77) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [A](#disposition-key) |
| [`test_set_default_datafolder_answer_yes`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L85) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [A](#disposition-key) |
| [`test_set_default_datafolder_answer_no`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L92) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [A](#disposition-key) |
| [`test_set_default_datafolder_alreadyexists`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L96) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [A](#disposition-key) |
| [`test_manage_basic_operation_of_dataset_database`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L103) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [B](#disposition-key) |
| [`test_add_a_dataset_from_path`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L120) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [B](#disposition-key) |
| [`test_add_a_dataset_from_datasetsfile_and_get_instrument_categories`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L134) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [E](#disposition-key) |
| [`test_model_operations`](../../tests/unit_tests/test_source_posterior_core_posterior.py#L169) | Unavailable · ImportError: cannot import name 'GaussianNoiseModel' from 'lisa.posterior.core.likelihood.gaussian_noisemodelconfiguration' | [B](#disposition-key) |

### test_source_posterior_core_prior

**I** · Legacy RV model and marginal/joint prior construction. [Module source](../../tests/unit_tests/test_source_posterior_core_prior.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_class_Name`](../../tests/unit_tests/test_source_posterior_core_prior.py#L78) | Unavailable · ImportError: cannot import name 'GravGroup' from 'lisa.posterior.exoplanet.model.gravgroup' | [D](#disposition-key) |

### test_source_posterior_exop_model

**I** · Exoplanet parametrisation and datasimulator construction. [Module source](../../tests/unit_tests/test_source_posterior_exop_model.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_basics`](../../tests/unit_tests/test_source_posterior_exop_model.py#L86) | Unavailable · ModuleNotFoundError: No module named 'lisa.posterior.core.prior.manager_prior' | [D](#disposition-key) |
| [`test_parametrisationfile`](../../tests/unit_tests/test_source_posterior_exop_model.py#L127) | Unavailable · ModuleNotFoundError: No module named 'lisa.posterior.core.prior.manager_prior' | [D](#disposition-key) |
| [`test_creation_datasimulator`](../../tests/unit_tests/test_source_posterior_exop_model.py#L161) | Unavailable · ModuleNotFoundError: No module named 'lisa.posterior.core.prior.manager_prior' | [D](#disposition-key) |

### test_source_posterior_exop_model_celestialbody

**U** · Planet and star objects and parameter basics. [Module source](../../tests/unit_tests/test_source_posterior_exop_model_celestialbody.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_basics`](../../tests/unit_tests/test_source_posterior_exop_model_celestialbody.py#L29) | Pass | Keep |

### test_source_tools_category

**U** · Category and mandatory-attribute metaclasses. [Module source](../../tests/unit_tests/test_source_tools_category.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_basics`](../../tests/unit_tests/test_source_tools_category.py#L53) | Pass | Keep |
| [`test_assertion_errors`](../../tests/unit_tests/test_source_tools_category.py#L61) | Pass | Keep |
| [`test_MandatoryReadOnlyAttr`](../../tests/unit_tests/test_source_tools_category.py#L71) | Pass | Keep |
| [`test_assertion_errors2`](../../tests/unit_tests/test_source_tools_category.py#L82) | Pass | Keep |

### test_source_tools_database_with_instrument_level

**U** · Instrument-level nested lookup and category/name/model queries. [Module source](../../tests/unit_tests/test_source_tools_database_with_instrument_level.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_add_rm_get_instcatlevel`](../../tests/unit_tests/test_source_tools_database_with_instrument_level.py#L29) | Error · AttributeError: 'DatabaseInstLevel' object has no attribute 'inst_categories' | [H](#disposition-key) |
| [`test_add_rm_get_instnamelevel`](../../tests/unit_tests/test_source_tools_database_with_instrument_level.py#L36) | Error · TypeError: DatabaseInstLevel.get_instnames() got an unexpected keyword argument 'inst_cat' | [H](#disposition-key) |
| [`test_add_rm_get_instmodellevel`](../../tests/unit_tests/test_source_tools_database_with_instrument_level.py#L46) | Error · TypeError: DatabaseInstLevel.get_instmodels() got an unexpected keyword argument 'inst_cat' | [H](#disposition-key) |
| [`test_addget_object`](../../tests/unit_tests/test_source_tools_database_with_instrument_level.py#L60) | Failure · AssertionError: {} != 'test' | [H](#disposition-key) |
| [`test_hasatleast1instmod`](../../tests/unit_tests/test_source_tools_database_with_instrument_level.py#L67) | Error · TypeError: DatabaseInstLevel.hasatleast1instmod() got an unexpected keyword argument 'inst_cat' | [H](#disposition-key) |

### test_source_tools_default_folders_data_run

**U** · Run/data folder selection, files and mocked confirmation. [Module source](../../tests/unit_tests/test_source_tools_default_folders_data_run.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_RunFolder_basics`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L50) | Error · TypeError: RunFolder.__init__() got an unexpected keyword argument 'run_folder' | [A](#disposition-key) |
| [`test_def_absolute_runfolder_doesnt_exist_dont_create`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L84) | Error · ModuleNotFoundError: No module named 'source' | [A](#disposition-key) |
| [`test_def_absolute_runfolder_doesnt_exist_create`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L92) | Error · ModuleNotFoundError: No module named 'source' | [A](#disposition-key) |
| [`test_def_default_runfolder_doesnt_exist_dont_create`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L103) | Error · ModuleNotFoundError: No module named 'source' | [A](#disposition-key) |
| [`test_DataFolder_basics`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L121) | Error · TypeError: RunFolder.__init__() got an unexpected keyword argument 'run_folder' | [A](#disposition-key) |
| [`test_def_absolute_datafolder_doesnt_exist_dont_create`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L155) | Error · ModuleNotFoundError: No module named 'source' | [A](#disposition-key) |
| [`test_def_absolute_datafolder_doesnt_exist_create`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L163) | Error · ModuleNotFoundError: No module named 'source' | [A](#disposition-key) |
| [`test_def_default_datafolder_doesnt_exist_dont_create`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L174) | Error · ModuleNotFoundError: No module named 'source' | [A](#disposition-key) |
| [`test_def_default_datafolder_doesnt_exist_create`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L182) | Error · ModuleNotFoundError: No module named 'source' | [A](#disposition-key) |

### test_source_tools_dico_database

**U** · Nested dict queries and lock behavior. [Module source](../../tests/unit_tests/test_source_tools_dico_database.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_Nesteddict_wlvl`](../../tests/unit_tests/test_source_tools_dico_database.py#L38) | Pass | Keep |
| [`test_Nesteddict_wfixellvlnb`](../../tests/unit_tests/test_source_tools_dico_database.py#L43) | Pass | Keep |
| [`test_Nesteddict_wfixellvlnb_get_lvl2_keys`](../../tests/unit_tests/test_source_tools_dico_database.py#L56) | Pass | Keep |
| [`test_Nesteddict_wfixellvlnb_get_lvl2_values`](../../tests/unit_tests/test_source_tools_dico_database.py#L67) | Pass | Keep |
| [`test_Nesteddict_wfixellvlnb_get_lvl3_keys`](../../tests/unit_tests/test_source_tools_dico_database.py#L79) | Pass | Keep |
| [`test_Nesteddict_wfixellvlnb_get_lvl3_values`](../../tests/unit_tests/test_source_tools_dico_database.py#L127) | Pass | Keep |
| [`test_lock`](../../tests/unit_tests/test_source_tools_dico_database.py#L203) | Pass | Keep |

### test_source_tools_function_w_doc

**U** · Callable metadata and forwarding. [Module source](../../tests/unit_tests/test_source_tools_function_w_doc.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_basics`](../../tests/unit_tests/test_source_tools_function_w_doc.py#L38) | Error · AttributeError: 'DocFunction' object has no attribute 'arg_list' | [F](#disposition-key) |

### test_source_tools_lockabledict

**U** · Filename helpers, formatting and dataset-name parsing. [Module source](../../tests/unit_tests/test_source_tools_lockabledict.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_basics`](../../tests/unit_tests/test_source_tools_lockabledict.py#L39) | Pass | Keep |
| [`test_basics_lock`](../../tests/unit_tests/test_source_tools_lockabledict.py#L48) | Pass | Keep |
| [`test_basics_copy`](../../tests/unit_tests/test_source_tools_lockabledict.py#L57) | Pass | Keep |

### test_source_tools_miscellaneous

**U** · Lockable dictionary creation, mutation and copying. [Module source](../../tests/unit_tests/test_source_tools_miscellaneous.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_spacestring_like`](../../tests/unit_tests/test_source_tools_miscellaneous.py#L37) | Unavailable · ImportError: cannot import name 'interpret_data_filename' from 'lisa.tools.miscellaneous' | [F](#disposition-key) |
| [`test_get_filename_from_filepath`](../../tests/unit_tests/test_source_tools_miscellaneous.py#L40) | Unavailable · ImportError: cannot import name 'interpret_data_filename' from 'lisa.tools.miscellaneous' | [F](#disposition-key) |
| [`test_get_filename_woext_from_filename`](../../tests/unit_tests/test_source_tools_miscellaneous.py#L45) | Unavailable · ImportError: cannot import name 'interpret_data_filename' from 'lisa.tools.miscellaneous' | [F](#disposition-key) |
| [`test_interpret_data_filename`](../../tests/unit_tests/test_source_tools_miscellaneous.py#L50) | Unavailable · ImportError: cannot import name 'interpret_data_filename' from 'lisa.tools.miscellaneous' | [F](#disposition-key) |

### test_source_tools_name

**U** · Name validation and prefix behavior. [Module source](../../tests/unit_tests/test_source_tools_name.py)

| Source line and case | Observed outcome | Disposition |
| --- | --- | --- |
| [`test_check_name_functions`](../../tests/unit_tests/test_source_tools_name.py#L33) | Pass | Keep |
| [`test_class_Name`](../../tests/unit_tests/test_source_tools_name.py#L47) | Error · NameError: name 'name_prefix' is not defined | [J](#disposition-key) |

## Disposition key

P1 is recommended before or alongside the start of the new architecture. P2 should land before migrating the affected functionality. P3 covers historical workflows and cleanup. Estimates describe a proposed change, subject to owner approval.

| Code | Classification and likely cause | Alternative coverage | Proposed disposition and scope |
| --- | --- | --- | --- |
| A | **Test maintenance.** Folder stubs target the previous constructor or try to set a read-only property. Seven confirmation tests patch the former `source` namespace. The blocked older Posterior module also intends to test folder behavior with outdated setup. | R01 verifies effective paths and noninteractive supplied configuration. Confirmation and missing-folder branches remain uncovered. | **Replace** constructor smoke and prompt mocks with current folder API tests using temporary roots. Small, P1 for paths used by R05. Retire duplicated historical constructor tests after replacement. |
| B | **Test maintenance and input portability.** Tests use `Posterior(object_name=...)`, the removed `dataset.Dataset`, and older dataset methods. The dataset test also points at an absent external K2 file. Older Posterior cases are blocked at module import and target the older construction workflow. | R01 public reader and R02 named indicator predictions cover actual tables and modeled indicators. Some dataset mutations, negative validation and the FWHM-specific routing remain uncovered. | **Repair or replace** with public construction, portable data and explicit dataset/indicator assertions. Small, P1 for ingestion contracts. Schedule FWHM-specific coverage before R16/R17. |
| C | **Environment/test design.** All five model configuration tests build a PHOENIX spectrum in shared setup. The first call imports missing optional package `expecto`. No PHOENIX fetch or model assertion ran. | R02/R03 cover batman, RadVel and outputs in named cases. No equivalent occultation, phase/Kelp selection matrix or native environment coverage exists. | **Repair** by narrowing optional spectrum dependencies to cases that need them and using vetted local fixtures. Medium, P2 before model-family migration. Qualify PHOENIX data separately if its test needs access. |
| D | **Test maintenance.** CHEOPS config imports a removed datasets-file module. Gaussian smoke imports removed noise classes. Prior construction imports an obsolete package export. Exoplanet construction imports the removed prior-manager module. Secondary-chain setup uses the old `GravGroup(dataset_db=...)` interface, and two names it uses are loaded only in the script entry point. | R03 verifies normalized additive Gaussian. R02 verifies selected marginal and joint priors, LC/RV/IND model outputs and grouped george GP. No corresponding shared-spline fixture, secondary-chain oracle or broader model matrix exists yet. | **Replace** obsolete integration/smoke scenarios with public config and deterministic scientific assertions. Small for extra Gaussian/prior cases, medium for CHEOPS and derived outputs. P2 at R12–R24 as relevant. |
| E | **Historical API.** The text-list reader and the old Posterior split-file workflow refer to `datasetsfile_db` operations from a superseded config generation. R04a captured the first import error and inventoried the hidden cases. | R01 covers supported Python-config loading. The older parser is outside the compatibility requirement. | **Retire** the split-file-only cases after confirming no live caller relies on that parser behavior. Retain any still-relevant dataset-validation assertions in supported fixtures. Small, P3. |
| F | **Test/API drift.** The prior manager moved, the Core_Model fake lacks mandatory declarations, parameter-container methods and categories changed, instrument names now use a Name object and category prefixes, DocFunction exposes separate mandatory/optional metadata, and the old filename parser import no longer exists. Distinct outcomes are recorded at each source line above. | Passing registration, category and dictionary tests cover some utility behavior. R01/R02 cover supported instrument lookup and callable metadata on actual configurations. | **Repair** focused tests against current contracts or use public-path replacements. Small per utility, medium as a batch. P1 for container/metadata contracts needed in R05/R06, otherwise P3. |
| G | **Confirmed production lookup defect.** Dataset-name lookup builds a two-part instrument key and recurses into a three-part-key API. The canonical current key returns the stored value. The documented dataset alias instead returns an empty container. See KI-13. | The same module passes direct nested writes, updates and lock sharing. R01/R02 exercise explicit full-name and dataset database views. | **Investigate** callers and agree the alias contract before a narrow correction. Small, P1 for any migration that uses this facade. Keep the failing test as evidence. |
| H | **Test/API drift.** The instrument-level tests use removed `inst_cat` keywords and the obsolete two-part lookup shorthand. Current source expects a full category/name/model key. | Nested dictionary tests pass and real fixture setup exercises canonical full names. | **Repair** lookup/query cases using current inputs. Small, P1 if reused for the resolved builder. Preserve canonical versus alias distinctions in KI-13. |
| J | **Confirmed test typo.** The fixture receives `prefix` but passes an undefined `name_prefix` to its superclass. | The same module's name-validation helper case passes. Repeated construction exercises some naming indirectly. | **Repair** the local dummy subclass and review its expectations against current Name behavior. Small, P1 for naming tests before R06. |
| K | **Confirmed test isolation issue and production edge defect.** Registry tests leave the process-wide instrument registry empty. The later dataset-database case passes alone. In discovery, validation loops over zero categories and returns uninitialized locals. See KI-14. | The isolated case verifies ordinary lookup. R01 tests normal registry population. No test covers graceful validation with an empty registry. | **Repair** test-owned registry setup/cleanup. Separately **investigate** the supported empty-registry contract before correcting production validation. Small, P1 for standard discovery. |


## Development and demonstration scripts

There are 23 `script_*.py` entry points separate from the 82 cases. The config and dataset-list files alongside them are inputs. These are exploratory workflows with top-level execution and no automated numerical assertions. The MCMC scripts set 10,000 steps and prompt for configuration review. Chain-analysis and plotting scripts assume existing run products and interactive or graphical usage. Source provenance does not establish that the scripts currently run.

| Directory | Entry points and intended science | Availability and recommended treatment |
| --- | --- | --- |
| [EDepthV](../../tests/dev_tests/EDepthV) | Nine scripts. MCMC, median chain analysis, eclipse-depth calculation, time series/periodogram (multi- and single-visit), correlations, and three phase-fold plots for transit, occultation and phase curves. | 174 of 180 listed input entries lack a matching basename in the checked-in tests/examples. Defer the full demo. Extract deterministic eclipse-depth and phase cases for R12/R13 where inputs are available. |
| [TTV](../../tests/dev_tests/TTV) | Nine scripts with the same workflow roles, using visit-dependent timing configuration. This is a photometry demonstration. | All 45 listed input entries lack a matching basename. Defer execution pending data and a current config. Capture representative timing variation when photometric family coverage reaches it. |
| [splinedec](../../tests/dev_tests/splinedec) | Five scripts. MCMC, median chain analysis, light-curve correlations, time-series/periodogram and phase-folded occultation display. | All six listed entries have counterparts in unit-test inputs. The script still depends on the historical interactive setup and run products. Replace as a regression source with bounded real multi-visit data at R22/R23. |

<details>
<summary>Development entry-point filenames</summary>

- **EDepthV** · `script_chainanalysis_initrun_median.py`, `script_mcmcexploration_initrun.py`, `script_occdepth.py`, `script_plot_LC_TSNGLSP.py`, `script_plot_LC_TSNGLSP_1visit.py`, `script_plot_LC_corr_plots.py`, `script_plot_LC_phasefolded_occultation.py`, `script_plot_LC_phasefolded_pc.py`, `script_plot_LC_phasefolded_transit.py`
- **TTV** · `script_chainanalysis_initrun_median.py`, `script_mcmcexploration_initrun.py`, `script_occdepth.py`, `script_plot_LC_TSNGLSP.py`, `script_plot_LC_TSNGLSP_1visit.py`, `script_plot_LC_corr_plots.py`, `script_plot_LC_phasefolded_occultation.py`, `script_plot_LC_phasefolded_pc.py`, `script_plot_LC_phasefolded_transit.py`
- **splinedec** · `script_chainanalysis_initrun_median.py`, `script_mcmcexploration_initrun.py`, `script_plot_LC_TSNGLSP.py`, `script_plot_LC_corr_plots.py`, `script_plot_LC_phasefolded_occultation.py`

</details>

## Scientific coverage gaps and maintenance order

- R04a prioritized portable public ingestion/configuration checks, current metadata and container contracts, and a decision on the dataset-name lookup defect. The [R04c maintenance results](#r04c-maintenance) record the completed test refresh. See the [implementation plan](IMPLEMENTATION_PLAN.md) for the remaining work before R05.
- The passing historical cases are mostly utilities. The new references cover additive Gaussian and two george group patterns with named vectors. Meaningful regressions are still needed for general LC/RV parameterization, occultations, analytic and optional phase families, celerite2, other jitter forms, and linear/shared spline and bispline adjustments. No passing historical assertion qualifies these paths.
- Expand prior coverage beyond the captured marginal and joint terms, including draw shape and support. Secondary chains, emcee persistence/restart, downstream predictions more broadly and parallel worker isolation each need their scheduled checks. Keep KI-06, KI-08, KI-10, KI-11 and KI-12 open for their planned tasks.

## R04c maintenance

The R04a results above and their raw report remain the historical baseline. The bounded refresh changed 14 modules. The new raw report records ordinary discovery and independent module outcomes. [R04c raw results](../../tests/architecture_refactoring/legacy_inventory_r04c.json)

The old interactive run-folder creation/refusal methods in `test_source_tools_default_folders_data_run` were replaced as a group. The supported run-folder interface accepts a real directory or a supplied RunFolder object, and rejects missing paths and files. Current data-folder tests still assert actual creation and refusal for missing custom and default paths. No old split-file module was retired. The indicator replacement covers portable FWHM dataset identity, category routing and measured/error columns. R02 continues to exercise modeled indicators. FWHM-specific modeling and detrending coverage remain deferred to the appropriate migration.

Registry tests now replace the singleton reference for their own scope and restore the original object even if an assertion fails. This applies to both instrument/dataset and prior registries. The original order-dependent dataset database test is unchanged and now passes in discovery, in isolation, and after the registry checks in either order. The original dataset-name alias assertion is unchanged and still fails (KI-13). The empty-registry production behavior remains open under KI-14.

| Module and current case | R04a discovery → R04c | Current disposition |
| --- | --- | --- |
| test_0_source_tools_default_folders_data_run · [`test_posterior_instance_creation_basic`](../../tests/unit_tests/test_0_source_tools_default_folders_data_run.py#L12) | error → pass | Replaced obsolete setup with current contract |
| test_1_source_posterior_core_posterior · [`test_posterior_instance_creation_basic`](../../tests/unit_tests/test_1_source_posterior_core_posterior.py#L13) | error → pass | Replaced obsolete setup with current contract |
| test_2_source_posterior_core_manager_inst_dataset · [`test_manage_dataset_associated_to_inst_category_database`](../../tests/unit_tests/test_2_source_posterior_core_manager_inst_dataset.py#L20) | pass → pass | Preserved assertions with isolated registry |
| test_2_source_posterior_core_manager_inst_dataset · [`test_manage_instrument_instance_associated_to_inst_name_database`](../../tests/unit_tests/test_2_source_posterior_core_manager_inst_dataset.py#L29) | pass → pass | Preserved assertions with isolated registry |
| test_2_source_posterior_core_manager_inst_dataset · [`test_list_registered_category_before_adding_instruments`](../../tests/unit_tests/test_2_source_posterior_core_manager_inst_dataset.py#L40) | new → error | Added active regression for KI-18 |
| test_2_source_posterior_core_manager_inst_dataset · [`test_manage_default_instrument_instance`](../../tests/unit_tests/test_2_source_posterior_core_manager_inst_dataset.py#L45) | pass → pass | Preserved assertions with isolated registry |
| test_3_source_posterior_exoplanet_indicator · [`test_default_properties`](../../tests/unit_tests/test_3_source_posterior_exoplanet_indicator.py#L17) | error → pass | Replaced obsolete setup with current contract |
| test_source_posterior_core_dataset · [`test_manage_default_instrument_instance`](../../tests/unit_tests/test_source_posterior_core_dataset.py#L24) | error → pass | Replaced obsolete setup with current contract |
| test_source_posterior_core_dataset · [`test_missing_uncertainty_column`](../../tests/unit_tests/test_source_posterior_core_dataset.py#L38) | new → pass | Added negative ingestion validation |
| test_source_posterior_core_dataset · [`test_store_loaded_table`](../../tests/unit_tests/test_source_posterior_core_dataset.py#L44) | new → error | Added active regression for KI-17 |
| test_source_posterior_core_instrument · [`test_instrument_and_default_instrument`](../../tests/unit_tests/test_source_posterior_core_instrument.py#L11) | failure → pass | Repaired current API contract |
| test_source_posterior_core_instrument · [`test_default_instrument_full_category`](../../tests/unit_tests/test_source_posterior_core_instrument.py#L17) | new → error | Added active regression for KI-19 |
| test_source_posterior_core_instrument · [`test_create_model_instance_without_params`](../../tests/unit_tests/test_source_posterior_core_instrument.py#L22) | failure → pass | Repaired current API contract |
| test_source_posterior_core_instrument · [`test_create_model_instance_with_params`](../../tests/unit_tests/test_source_posterior_core_instrument.py#L30) | failure → pass | Repaired current API contract |
| test_source_posterior_core_manager_prior · [`test_manage_priors_database`](../../tests/unit_tests/test_source_posterior_core_manager_prior.py#L13) | unavailable → pass | Repaired current API contract |
| test_source_posterior_core_model_coremodel · [`test_basics`](../../tests/unit_tests/test_source_posterior_core_model_coremodel.py#L28) | error → pass | Repaired current API contract |
| test_source_posterior_core_model_coremodel · [`test_manage_paramcontainers`](../../tests/unit_tests/test_source_posterior_core_model_coremodel.py#L38) | error → pass | Repaired current API contract |
| test_source_posterior_core_model_paramcontainer_database · [`test_operations_standardparamcontainers`](../../tests/unit_tests/test_source_posterior_core_model_paramcontainer_database.py#L24) | failure → pass | Repaired current API contract |
| test_source_posterior_core_model_paramcontainer_database · [`test_operations_instrumentparamcontainers`](../../tests/unit_tests/test_source_posterior_core_model_paramcontainer_database.py#L43) | error → pass | Repaired current API contract |
| test_source_tools_database_with_instrument_level · [`test_add_rm_get_instcatlevel`](../../tests/unit_tests/test_source_tools_database_with_instrument_level.py#L15) | error → pass | Repaired current API contract |
| test_source_tools_database_with_instrument_level · [`test_add_rm_get_instnamelevel`](../../tests/unit_tests/test_source_tools_database_with_instrument_level.py#L23) | error → pass | Repaired current API contract |
| test_source_tools_database_with_instrument_level · [`test_add_rm_get_instmodellevel`](../../tests/unit_tests/test_source_tools_database_with_instrument_level.py#L32) | error → pass | Repaired current API contract |
| test_source_tools_database_with_instrument_level · [`test_addget_object`](../../tests/unit_tests/test_source_tools_database_with_instrument_level.py#L43) | failure → pass | Repaired current API contract |
| test_source_tools_database_with_instrument_level · [`test_hasatleast1instmod`](../../tests/unit_tests/test_source_tools_database_with_instrument_level.py#L49) | error → pass | Repaired current API contract |
| test_source_tools_default_folders_data_run · [`test_RunFolder_basics`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L29) | error → pass | Repaired current API contract |
| test_source_tools_default_folders_data_run · [`test_run_folder_rejects_missing_path`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L43) | superseded run-folder scenario → pass | Replacement for old run-folder prompt branch |
| test_source_tools_default_folders_data_run · [`test_run_folder_rejects_file`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L50) | superseded run-folder scenario → pass | Replacement for old run-folder prompt branch |
| test_source_tools_default_folders_data_run · [`test_run_folder_preserves_supplied_folder_object`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L57) | superseded run-folder scenario → pass | Replacement for old run-folder prompt branch |
| test_source_tools_default_folders_data_run · [`test_DataFolder_basics`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L66) | error → pass | Repaired current API contract |
| test_source_tools_default_folders_data_run · [`test_def_absolute_datafolder_doesnt_exist_dont_create`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L79) | error → pass | Repaired current API contract |
| test_source_tools_default_folders_data_run · [`test_def_absolute_datafolder_doesnt_exist_create`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L91) | error → pass | Repaired current API contract |
| test_source_tools_default_folders_data_run · [`test_def_default_datafolder_doesnt_exist_create`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L100) | error → pass | Repaired current API contract |
| test_source_tools_default_folders_data_run · [`test_def_default_datafolder_doesnt_exist_dont_create`](../../tests/unit_tests/test_source_tools_default_folders_data_run.py#L111) | error → pass | Repaired current API contract |
| test_source_tools_function_w_doc · [`test_basics`](../../tests/unit_tests/test_source_tools_function_w_doc.py#L11) | error → pass | Repaired current API contract |
| test_source_tools_miscellaneous · [`test_spacestring_like`](../../tests/unit_tests/test_source_tools_miscellaneous.py#L12) | unavailable → pass | Repaired current API contract |
| test_source_tools_miscellaneous · [`test_get_filename_from_filepath`](../../tests/unit_tests/test_source_tools_miscellaneous.py#L16) | unavailable → pass | Repaired current API contract |
| test_source_tools_miscellaneous · [`test_get_filename_woext_from_filename`](../../tests/unit_tests/test_source_tools_miscellaneous.py#L20) | unavailable → pass | Repaired current API contract |
| test_source_tools_miscellaneous · [`test_interpret_data_filename`](../../tests/unit_tests/test_source_tools_miscellaneous.py#L24) | unavailable → pass | Repaired current API contract |
| test_source_tools_name · [`test_check_name_functions`](../../tests/unit_tests/test_source_tools_name.py#L11) | pass → pass | Preserved check |
| test_source_tools_name · [`test_class_Name`](../../tests/unit_tests/test_source_tools_name.py#L20) | error → pass | Repaired current API contract |

### Deferred scopes

Six unavailable imports still block 19 historical cases. They are the decorrelation config, datasets-file reader, Gaussian likelihood smoke, older Posterior split-file workflow, older prior/model setup, and exoplanet model modules. The five PHOENIX setup errors and the secondary-chain setup error remain deferred. The old split-file reader and split-file-only workflow cases remain retirement candidates after extracting relevant input validation, as described in disposition E. No optional scientific dependency was installed. Development and demonstration scripts retain their R04a status.

## Post-R04c relevance review

These are recommended dispositions based on the existing evidence and the approved target architecture. The original outcomes and test files remain as recorded. [Permanent test maintenance principle](../../AGENTS.md#historical-tests) · [Approved target architecture](TARGET_ARCHITECTURE.md)

| Disposition | Cases and rationale |
| --- | --- |
| Keep the contract and fill gaps where needed | Preserve public configuration, dataset identity and ingestion, and invalid-input coverage in R05. R01/R03 and the R04c portable tests already cover normal paths. Extract any distinct validation assertion from the unavailable Posterior workflow before retiring the old setup. Keep the KI-13 reproduction while the alias contract is reviewed. Preserve evidence for KI-14 and KI-17–KI-19 while support decisions are pending. |
| Defer coverage to the migration that owns it | Split the five PHOENIX-blocked cases by scientific family. Keep deterministic orbital/RV, transit, occultation and phase checks where R02/R03 leave gaps. Qualify PHOENIX only for models that need it. Replace the old CHEOPS decorrelation config with a supported representative spline/bispline case in R22/R23. Replace legacy prior and exoplanet builder assertions that still matter with resolved-parameter, selection or numerical tests at R06 and the relevant model and prior migrations. Replace the secondary-chain case at R24 with a deterministic derived-output check. |
| Retirement candidates | Remove the split-file parser and split-file-only workflow tests in a separately authorized pass once useful validation assertions have a home. Retire duplicated path and prompt cases in the unavailable Posterior module where the R04c folder tests cover them. The old Gaussian smoke test is a retirement candidate because R03 independently verifies normalized additive-jitter likelihoods. Additional Gaussian variance forms and grouping belong in R11. Retire legacy parameter-file and builder assertions when they only check replaced interfaces. |
| Owner input if a workflow still depends on it | Identify any active analysis or external script that depends on the split-file reader, dataset-keyed access to generated functions, cached raw tables, or direct generic default instruments. Provide a representative workflow if a particular secondary-chain output or optional PHOENIX model needs continuity beyond the planned migration. None of these questions requires repairing the old tests now. |

Some R04c tests are useful mainly as checks of the legacy implementation. Reassess the standalone RunFolder and no-argument Posterior smoke checks, fake `Core_Model` setup, prior singleton mechanics and nested `DatabaseInstLevel` bookkeeping once the resolved front end and callable views are qualified. Consolidate them where public-path tests already cover the same behavior. Keep the distinct assertions for state isolation, canonical identity, parameter binding, and callable metadata while their contracts remain supported. [Issue relevance and recommended timing](KNOWN_ISSUES.md#post-r04c-relevance-review)

The owner approved these dispositions and closed the general historical test maintenance phase. Address outstanding cases with the migrations that need their coverage. Historical split-file compatibility is outside the supported scope. Retain the historical evidence and carry forward only distinct assertions relevant to the supported Python configuration.
