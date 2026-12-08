.. _episode_12_esmvalcoreapi:

*****************************************************************
What is ESMValCore API and using it in a Jupyter notebook
*****************************************************************

.. admonition:: Overview
   :class: note

   .. grid:: 2
      :gutter: 1
      :margin: 3 3 0 5

      .. grid-item-card:: Timings
         :columns: 12

         * Teaching: 20 min
         * Exercises: 40 min

      .. grid-item-card:: Questions

         * How to find data for ESMValTool in a Jupyter Notebook?
         * How to use preprocessor functions?

      .. grid-item-card:: Objectives

         * Use the ``Dataset`` object
         * Import and use preprocessor functions
         * View and check the data

      .. grid-item-card:: Compatibility
         :columns: 12

         ESMValTool and ESMValCore v2.16.0


In this episode we will introduce the ESMValCore API in a Jupyter notebook.
ESMValTool acts as a wrapper and collection of recipes, diagnostics,
and CMORizers for observations that is built on top of ESMValCore,
which has the core functionality.
A schematic overview is depicted below.

.. figure:: files/esmvaltool_architecture.png
   :alt: Schematic overview of the architecture of ESMValTool and ESMValCore

Using the functionalities in the ESMValCore light blue box
in this modular way allows users to use existing code
to explore and build insights in the data.
It can also help them to build and write a recipe and diagnostic script,
as described in the previous episodes
:doc:`episode_7_preprocessor` and :doc:`episode_9_diagnostics`.

This episode is reformatted from material from this
`blog post <https://blog.esciencecenter.nl/easy-ipcc-part-1-step-by-step-explanation-of-the-code-9b0a8ba1e12f>`_
by Peter Kalverla.
There is also material from the
`example notebooks <https://docs.esmvaltool.org/projects/ESMValCore/en/latest/notebooks/index.html>`_
and the
`API reference documentation <https://docs.esmvaltool.org/projects/ESMValCore/en/latest/api/esmvalcore.html>`_.

Start JupyterLab
================

A `Jupyter notebook <https://jupyter.org/>`_ is an interactive document
where you can run code alongside markdown cells
for explanation text and images.
All Python code in this episode was written to be in a Python cell
of a Jupyter notebook.

If you are using an HPC server, it may provide a service
which can start up an interactive job with JupyterLab running for you.
This would be convenient for this exercise,
because you can also access the data stored at those HPC servers, for example:

* `ARE <https://opus.nci.org.au/spaces/Help/pages/162431120/ARE+User+Guide>`_
  at NCI's Gadi in Australia
* `Jupyterhub@DKRZ <https://docs.dkrz.de/doc/software%26services/jupyterhub/index.html>`_
* `JASMIN Notebooks Service <https://help.jasmin.ac.uk/docs/software-on-jasmin/jasmin-notebook-service/>`_

Whether on an HPC server or your personal computer,
you will need to use a Python environment with ESMValCore
(the :doc:`episode_3_installation` episode can help with this)
and `JupyterLab <https://jupyter.org/install>`_.
There may be one available, for example
`with ARE mentioned above
<https://opus.nci.org.au/spaces/NDP/pages/264404346/ESMValTool+and+ESMValCore>`_,
see also the :ref:`installation documentation <install>`.

Configuration in the notebook
=============================

We can look at the configuration, by default read from
``~/.config/esmvaltool``, by calling the ``CFG`` object
as a dictionary structure.
This gives us the ability to edit the settings.
ESMValTool can automatically download the climate data files
required to run a recipe for you.
You can check your download directory and the output directory
where your recipe runs will be saved.
This ``CFG`` object is from the ``config`` module in the ESMValCore API,
for more details see the
`API documentation <https://docs.esmvaltool.org/projects/ESMValCore/en/latest/api/esmvalcore.config.html>`_.

.. admonition:: Inspect the configuration
   :class: admonition-todo

   Call the ``CFG`` object in a Jupyter notebook and inspect the values.
   Check the output directory and change it.

   .. dropdown:: Solution
      :color: secondary
      :icon: eye

      .. code-block:: python

         from esmvalcore.config import CFG
         # call CFG object like this
         CFG

      .. code-block:: python

         print(CFG['output_dir'])
         # edit directory
         CFG['output_dir'] = '/scratch/$USERNAME/esmvaltool_outputs'

Find datasets with facets
=========================

Facets are key names and their values which help define the dataset.
They are used to find the particular dataset.
See the **Adding a dataset entry** section
in the :doc:`episode_7_preprocessor` episode for examples.
We can use this in a Jupyter notebook,
including filling out the facets for the data definition.
To do this we will use the ``Dataset`` object from the API.
Let's look at this example, which you can copy to a Jupyter notebook.

.. code-block:: python

   from esmvalcore.dataset import Dataset

   dataset = Dataset(
       short_name='tos',
       mip='Omon',
       project='CMIP6',
       exp='historical',
       dataset='ACCESS-ESM1-5',
       ensemble='r4i1p1f1',
       grid='gn',
   )
   dataset.augment_facets()
   print(dataset)

.. admonition:: Pro tip: Augmented facets in the output
   :class: note

   When running a recipe, there is a ``_filled`` recipe YAML file
   in the output ``run`` folder, which contains the augmented facets.

   .. code-block:: bash

      esmvaltool run examples/recipe_python.yml

   .. dropdown:: Example recipe output folder
      :color: secondary
      :icon: eye

      .. code-block:: text

         esmvaltool_output/recipe_python_20240729_043707/run
         ├── cmor_log.txt
         ├── map
         ├── timeseries
         ├── recipe_python_filled.yml
         ├── recipe_python.yml
         ├── main_log_debug.txt
         ├── main_log.txt
         └── resource_usage.txt

.. admonition:: Search available data
   :class: admonition-todo

   Search from files available locally with the wildcard ``'*'``
   to get all the available datasets.
   How can you search for all available ensembles?

   .. dropdown:: Solution
      :color: secondary
      :icon: eye

      .. code-block:: python

         dataset_search = Dataset(
             short_name='tos',
             mip='Omon',
             project='CMIP6',
             exp='historical',
             dataset='ACCESS-ESM1-5',
             ensemble='*',
             grid='gn',
         )
         ensemble_datasets = list(dataset_search.from_files())

         print([ds['ensemble'] for ds in ensemble_datasets])

.. admonition:: Add supplementary variables
   :class: admonition-todo

   Supplementary variables can be added to the ``Dataset`` object.
   They are used by certain preprocessors
   such as area statistics and weighting.
   Add the area file to this ``Dataset``.

   .. dropdown:: Solution
      :color: secondary
      :icon: eye

      .. code-block:: python

         # Discard augmented facets as they will be different for areacello
         dataset = Dataset(**dataset.minimal_facets)

         # Add areacello as supplementary dataset
         dataset.add_supplementary(short_name='areacello', mip='Ofx')

         # Autocomplete and inspect
         dataset.augment_facets()
         print(dataset.summary())

.. admonition:: Loading the data and inspecting it
   :class: admonition-todo

   Load the data and have a look at the resulting cube.

   .. code-block:: python

      # Before loading, check the location of the files
      print(dataset.files)

      cube = dataset.load()
      cube

   .. dropdown:: Output
      :color: secondary
      :icon: eye

      .. code-block:: text

         sea_surface_temperature / (degC)          (time: 1980; cell index...: 300; cell inde...: 360)
             Dimension coordinates:
                 time                                   x                  -                   -
                 cell index along second dimension      -                  x                   -
                 cell index along first dimension       -                  -                   x
             Auxiliary coordinates:
                 latitude                               -                  x                   x
                 longitude                              -                  x                   x
             Cell measures:
                 cell_area                              -                  x                   x
             Cell methods:
                 0                                 area: mean where sea
                 1                                 time: mean
             Attributes:
                 Conventions                       'CF-1.7 CMIP-6.2'
                 activity_id                       'CMIP'
                 branch_method                     'standard'
                 branch_time_in_child              0.0
                 branch_time_in_parent             -594980
                 cmor_version                      '3.4.0'
                 data_specs_version                '01.00.30'
                 experiment                        'all-forcing simulation of the recent past'
                 experiment_id                     'historical'
                 external_variables                'areacello'
                 forcing_index                     1
                 frequency                         'mon'
                 further_info_url                  'https://furtherinfo.es-doc.org/ ...'
                 grid                              'native atmosphere N96 grid (145x192 latxlon)'
                 grid_label                        'gn'
                 initialization_index              1
                 institution                       'Commonwealth Scientific and Industrial Research  ...'
                 institution_id                    'CSIRO'
                 license                           'CMIP6 model data produced by CSIRO is  ...'
                 mip_era                           'CMIP6'
                 nominal_resolution                '250 km'
                 notes                             "Exp: ESM-historical; Local ID: HI-08; "
                 parent_activity_id                'CMIP'
                 parent_experiment_id              'piControl'
                 parent_mip_era                    'CMIP6'
                 parent_source_id                  'ACCESS-ESM1-5'
                 parent_time_units                 'days since 1850-1-1 00:00:00'
                 parent_variant_label              'r1i1p1f1'
                 physics_index                     1
                 product                           'model-output'
                 realization_index                 4
                 realm                             'ocean'
                 run_variant                       'forcing: GHG, Oz, SA, Sl, Vl, BC, OC, (GHG = ...'
                 source                            'ACCESS-ESM1.5 (2019): \naerosol: CLASSIC (v1.0) ...'
                 source_id                         'ACCESS-ESM1-5'
                 source_type                       'AOGCM'
                 sub_experiment                    'none'
                 sub_experiment_id                 'none'
                 table_id                          'Omon'
                 table_info                        'Creation Date:(30 April 2019) MD5:'
                 title                             'ACCESS-ESM1-5 output prepared for CMIP6'
                 variable_id                       'tos'
                 variant_label                     'r4i1p1f1'
                 version                           'v20200529'

Preprocessors
=============

As mentioned in previous lessons, preprocessors are a set of functions
that can be applied in a centralised, documented and efficient way.
There is a broad range of operations that are commonly applied to input data
before diagnostics or metrics are calculated.
Using preprocessors, they can be applied to all the datasets in a recipe
consistently.
See the :ref:`preprocessor documentation <esmvalcore:preprocessor>`
to read further.
We can use these preprocessor functions in a Jupyter notebook
to help us develop and inspect our diagnostic.

.. admonition:: Exercise: apply preprocessors using the API
   :class: admonition-todo

   See the
   `API reference <https://docs.esmvaltool.org/projects/ESMValCore/en/latest/api/esmvalcore.preprocessor.html>`_
   to check the arguments of the preprocessor functions.
   For this exercise, find:

   1. The global mean,
   2. Then the anomalies, which we can get monthly,
   3. Then aggregate annually for plotting and inspect the cube.

   .. dropdown:: Solution
      :color: secondary
      :icon: eye

      .. code-block:: python

         from esmvalcore.preprocessor import annual_statistics, anomalies, area_statistics

         # Set the reference period for anomalies
         reference_period = {
             "start_year": 1950, "start_month": 1, "start_day": 1,
             "end_year": 1979, "end_month": 12, "end_day": 31,
         }

         cube = area_statistics(cube, operator='mean')
         cube = anomalies(cube, reference=reference_period, period='month')
         cube = annual_statistics(cube, operator='mean')
         cube.convert_units('degrees_C')
         cube

      .. code-block:: text

         sea_surface_temperature / (degrees_C)     (time: 165)
             Dimension coordinates:
                 time                                   x
             Auxiliary coordinates:
                 year                                   x
             Scalar coordinates:
                 cell index along first dimension  179, bound=(0, 359)
                 cell index along second dimension 149, bound=(0, 299)
                 latitude                          6.0 degrees_north, bound=(-78.0, 90.0) degrees_north
                 longitude                         179.9867706298828 degrees_east,
         bound=(0.0, 359.9735412597656) degrees_east
             Cell methods:
                 0                                 area: mean where sea
                 1                                 time: mean
                 2                                 latitude: longitude: mean
                 3                                 year: mean

.. admonition:: Note: Warnings
   :class: note

   When the notebook cell runs, you may get some warnings.
   These would be similar to what is in the ``main_log.txt``
   and ``main_log_debug.txt`` files in the output of a recipe run.
   The warnings can come from any of the Python libraries
   used to process the data.
   If they are just warnings, the cell can still complete and return an output.

   .. dropdown:: Example warnings
      :color: secondary
      :icon: eye

      .. figure:: files/preproc_warnings.png
         :alt: Example of warnings shown in a notebook cell

Custom code
===========

So far we have solely used ESMValCore.
However, you can use your own custom code,
and being in a notebook means you can try it straight away.
Now, continue with other libraries, such as ``xarray``,
and make custom plots.

.. code-block:: python

   import xarray as xr
   da = xr.DataArray.from_iris(cube)
   da.plot()
   print(da)

Plot data
---------

The output from the preprocessor functions are Iris cubes.
`Iris <https://scitools-iris.readthedocs.io/en/latest/index.html>`_
has wrappers for `matplotlib <https://matplotlib.org/>`_ to
`plot the processed cubes
<https://scitools-iris.readthedocs.io/en/latest/userguide/plotting_a_cube.html>`_.
This is useful in a notebook to help develop your recipe
with the ESMValCore preprocessors.

.. code-block:: python

   from iris import quickplot
   quickplot.plot(cube)

Build workflow and diagnostic
=============================

.. admonition:: Exercise: Easy IPCC plot for sea surface temperature
   :class: admonition-todo

   Let's pull some of these bits together to build a diagnostic.

   * Using the ``Dataset`` object, make a template which we can use
     to find multiple datasets we want to analyse together
     for the variable ``tos``.
   * The datasets are ``"CESM2", "MPI-ESM1-2-LR", "ACCESS-ESM1-5"``
     and the experiments ``'ssp126', 'ssp585'`` together with ``historical``.
     Iterate to build a list of datasets.
   * Apply the preprocessors to each dataset and plot the result.

   .. dropdown:: Solution
      :color: secondary
      :icon: eye

      .. code-block:: python

         import cf_units
         import matplotlib.pyplot as plt
         from iris import quickplot

         from esmvalcore.config import CFG
         from esmvalcore.dataset import Dataset
         from esmvalcore.preprocessor import annual_statistics, anomalies, area_statistics


         # Declare common dataset facets
         template = Dataset(
             short_name='tos',
             mip='Omon',
             project='CMIP6',
             exp='*',  # We'll fill this below
             dataset='*',  # We'll fill this below
             ensemble='r4i1p1f1',
             grid='gn',
         )

         # Substitute data sources and experiments
         datasets = []
         for dataset_id in ["CESM2", "MPI-ESM1-2-LR", "ACCESS-ESM1-5"]:
             for experiment_id in ['ssp126', 'ssp585']:
                 dataset = template.copy(dataset=dataset_id, exp=['historical', experiment_id])
                 dataset.add_supplementary(short_name='areacello', mip='Ofx', exp='historical')
                 dataset.augment_facets()
                 datasets.append(dataset)

         # Set the reference period for anomalies
         reference_period = {
             "start_year": 1950, "start_month": 1, "start_day": 1,
             "end_year": 1979, "end_month": 12, "end_day": 31,
         }

         # Load, pre-process, and plot the cubes
         for dataset in datasets:
             cube = dataset.load()
             cube = area_statistics(cube, operator='mean')
             cube = anomalies(cube, reference=reference_period, period='month')  # notice 'month'
             cube = annual_statistics(cube, operator='mean')
             cube.convert_units('degrees_C')

             # Make sure all datasets use the same calendar for plotting
             tcoord = cube.coord('time')
             tcoord.units = cf_units.Unit(tcoord.units.origin, calendar='gregorian')

             # Plot
             quickplot.plot(cube, label=f"{dataset['dataset']} - {dataset['exp']}")

         # Show the plot
         plt.legend()
         plt.show()

.. admonition:: Pro tip: Convert to recipe
   :class: note

   We can use a helper to start making a recipe.
   A recipe can be used for reproducibility of an analysis.
   The helper lists the datasets in recipe format,
   and we would then still have to create the preprocessors
   and the diagnostic script.

   .. code-block:: python

      from esmvalcore.dataset import datasets_to_recipe
      import yaml

      for dataset in datasets:
          dataset.facets['diagnostic'] = 'easy_ipcc'
      print(yaml.safe_dump(datasets_to_recipe(datasets)))

   .. dropdown:: Output
      :color: secondary
      :icon: eye

      .. code-block:: yaml

         datasets:
         - dataset: ACCESS-ESM1-5
           exp:
           - historical
           - ssp126
         - dataset: ACCESS-ESM1-5
           exp:
           - historical
           - ssp585
         - dataset: CESM2
           exp:
           - historical
           - ssp126
         - dataset: CESM2
           exp:
           - historical
           - ssp585
         - dataset: MPI-ESM1-2-LR
           exp:
           - historical
           - ssp126
         - dataset: MPI-ESM1-2-LR
           exp:
           - historical
           - ssp585
         diagnostics:
           easy_ipcc:
             variables:
               tos:
                 ensemble: r4i1p1f1
                 grid: gn
                 mip: Omon
                 project: CMIP6
                 supplementary_variables:
                 - exp: historical
                   mip: Ofx
                   short_name: areacello
                 timerange: 1850/2100

.. admonition:: Run through the minimal example notebook
   :class: admonition-todo

   You can download an example notebook file
   :download:`here <files/Minimal_example.ipynb>`.
   This notebook includes:

   * Plot 2D field on a map
   * Hovmöller diagram
   * Wind speed over Australia
   * Air potential temperature (3D data) transect
   * Australian mean temperature timeseries

.. admonition:: Exercise: Sea-ice area
   :class: admonition-todo

   Use observation data and two model datasets to show trends in sea ice.

   * Use the variable ``siconc``, which is a fraction in percent (0-100).
   * Use the datasets:

     * ``dataset: 'ACCESS-ESM1-5', exp: 'historical', ensemble: 'r1i1p1f1', timerange: '1960/2010'``
     * ``dataset: 'BCC-CSM2-MR', exp: 'piControl', ensemble: 'r1i1p1f1', timerange: '1960/2010'``

   * Use the observations:

     * ``dataset: 'NSIDC-G02202-sh', tier: '3', version: '4', timerange: '1979/2018'``
     * or use other ``siconc``
       :ref:`observations <inputdata_observations>`

   Then:

   1. Extract the Southern Hemisphere.
   2. Use only valid values (15-100 %).
   3. Sum the sea-ice area, which is the fraction multiplied
      by the cell area and summed.
   4. Plot the yearly minimum and maximum value.

   The solution notebook can be downloaded
   :download:`here <files/example_seaicearea.ipynb>`.

   .. dropdown:: 1. Define datasets
      :color: secondary
      :icon: eye

      .. code-block:: python

         from esmvalcore.dataset import Dataset
         obs = Dataset(
             short_name='siconc', mip='SImon', project='OBS6', type='reanaly',
             dataset='NSIDC-G02202-sh', tier='3', version='4', timerange='1979/2018',
         )
         # Add areacello as supplementary dataset
         obs.add_supplementary(short_name='areacello', mip='Ofx')

         model = Dataset(
             short_name='siconc', mip='SImon', project='CMIP6', activity='CMIP',
             dataset='ACCESS-ESM1-5', ensemble='r1i1p1f1', grid='gn', exp='historical',
             timerange='1960/2010', institute='*',
         )

         pi_facets = {'dataset': 'BCC-CSM2-MR', 'exp': 'piControl', 'activity': 'CMIP'}

         model.add_supplementary(short_name='areacello', mip='Ofx')

         model_pi = model.copy(**pi_facets)

   .. dropdown:: Tip: Check that dataset files can be found
      :color: secondary
      :icon: eye

      The observational dataset used is Tier 3,
      so it has some licensing restrictions.
      Check that files can be found for all the datasets:

      .. code-block:: python

         for ds in [model, model_pi, obs]:
             print(ds['dataset'], ' : ', ds.files)
             print(ds.supplementaries[0].files)

      You can try to find and add another observational dataset, e.g.:

      .. code-block:: python

         obs_other = Dataset(
             short_name='siconc', mip='*', project='OBS', type='*',
             dataset='*', tier='*', timerange='1979/2018')

         obs_other.files

   .. dropdown:: 2. Use ESMValCore API preprocessors on the datasets and plot results
      :color: secondary
      :icon: eye

      .. code-block:: python

         import iris
         import matplotlib.pyplot as plt
         from iris import quickplot
         from esmvalcore.preprocessor import (
             mask_outside_range,
             extract_region,
             area_statistics,
             annual_statistics,
         )

         load_data = [model, model_pi, obs]

         # function to use for both min and max ['max', 'min']

         def trends_seaicearea(min_max):
             plt.clf()
             for data in load_data:
                 cube = data.load()
                 cube = mask_outside_range(cube, 15, 100)
                 cube = extract_region(cube, 0, 360, -90, 0)
                 cube = area_statistics(cube, 'sum')
                 cube = annual_statistics(cube, min_max)
                 iris.util.promote_aux_coord_to_dim_coord(cube, 'year')
                 cube.convert_units('km2')
                 label_name = data['dataset']
                 print(label_name, cube.shape)
                 quickplot.plot(cube, label=label_name)

             plt.title(f'Trends in Sea-Ice {min_max.title()}ima')
             plt.ylabel('Sea-Ice Area (km2)')
             plt.legend()

         trends_seaicearea('min')

Congratulations!
----------------

You have used the ESMValCore API in a Jupyter notebook
to find, load, preprocess, and plot data.

.. admonition:: Key points
   :class: important

   * The API can be used as a helper to develop recipes.
   * Preprocessors can be used in a Jupyter notebook to check the output.
   * Use the ``datasets_to_recipe`` helper to start making recipes.
