.. _episode_9_diagnostics:

**********************************
Writing your own diagnostic script
**********************************

.. admonition:: Overview
   :class: note

   .. grid:: 2
      :gutter: 1
      :margin: 3 3 0 5

      .. grid-item-card:: Timings
         :columns: 12

         * Teaching: 20 min
         * Exercises: 30 min

      .. grid-item-card:: Questions

         * How do I write a new diagnostic in ESMValTool?
         * How do I use the preprocessor output in a Python diagnostic?

      .. grid-item-card:: Objectives

         * Write a new Python diagnostic script.
         * Explain how a diagnostic script reads the preprocessor output.

      .. grid-item-card:: Compatibility
         :columns: 12

         ESMValTool v2.16.0


Introduction
============

The diagnostic script is an important component of ESMValTool and it is where
the scientific analysis or performance metric is implemented.
With ESMValTool, you can adapt an existing diagnostic or write a new script
from scratch.
Diagnostics can be written in a number of open source languages such as
Python, R and NCL, but we will focus on understanding and writing Python
diagnostics in this lesson.

In this lesson, we will explain how to find an existing diagnostic and run it
using ESMValTool installed in editable/development mode.
For a development installation, see the instructions in the lesson
:doc:`episode_8_development`.
Also, we will work with the recipe
`recipe_python.yml <https://github.com/ESMValGroup/ESMValTool/blob/main/esmvaltool/recipes/examples/recipe_python.yml>`_
and the diagnostic script
`diagnostic.py <https://github.com/ESMValGroup/ESMValTool/blob/main/esmvaltool/diag_scripts/examples/diagnostic.py>`_
called by this recipe that we have seen in the lesson
:doc:`episode_5_recipe`.

Let's get started!

Understanding an existing Python diagnostic
===========================================

If you clone the ESMValTool repository, a folder called ``ESMValTool`` is
created in your home/working directory, see the instructions in the lesson
:doc:`episode_8_development`.

The folder ``ESMValTool`` contains the source code of the tool.
We can find the recipe ``recipe_python.yml`` and the Python script
``diagnostic.py`` in these directories:

* *~/ESMValTool/esmvaltool/recipes/examples/recipe_python.yml*
* *~/ESMValTool/esmvaltool/diag_scripts/examples/diagnostic.py*

Let's have a look at the code in ``diagnostic.py``.
For reference, we show the diagnostic code in the dropdown box below.
There are four main sections in the script:

* A description, i.e. the ``docstring`` (line 1).
* Import statements (line 3-17).
* Functions that implement our analysis and record provenance (line 22-115).
* A typical Python top-level script, i.e. ``if __name__ == '__main__'``
  (line 118-120).

.. dropdown:: ``diagnostic.py``
   :color: secondary
   :icon: eye

   .. literalinclude:: ../../../../esmvaltool/diag_scripts/examples/diagnostic.py
      :language: python
      :linenos:

.. admonition:: What is the starting point of a diagnostic?
   :class: admonition-todo

   1. Can you spot a function called ``main`` in the code above?
   2. What are its input arguments?
   3. How many times is this function mentioned?

   .. dropdown:: Answer
      :color: secondary
      :icon: eye

      1. The ``main`` function is defined in line 68 as ``main(cfg)``.
      2. The input argument to this function is the variable ``cfg``, a Python
         dictionary that holds all the necessary information needed to run the
         diagnostic script such as the location of input data and various
         settings.
         We will next parse this ``cfg`` variable in the ``main`` function and
         extract information as needed to do our analyses (e.g. in line 71).
      3. The ``main`` function is called near the very end on line 120.
         So, it is mentioned twice in our code: once where it is called by the
         top-level Python script and once where it is defined.

.. admonition:: The function ``run_diagnostic``
   :class: note

   The function ``run_diagnostic`` (line 119) is a context manager provided
   with ESMValTool and is the main entry point for most Python diagnostics.

Preprocessor-diagnostic interface
=================================

In the previous exercise, we have seen that the variable ``cfg`` is the input
argument of the ``main`` function.
The first argument passed to the diagnostic via the ``cfg`` dictionary is a
path to a file called ``settings.yml``.
The ESMValTool documentation page provides an overview of what is in this
file, see
`Diagnostic script interfaces <https://docs.esmvaltool.org/projects/ESMValCore/en/latest/develop/interfaces.html>`_.

.. admonition:: What information do I need when writing a diagnostic script?
   :class: admonition-todo

   In the :doc:`episode_4_configuration` episode, we saw how to change the
   configuration settings before running a recipe.
   First set the option ``remove_preproc_dir`` to ``false`` in your
   configuration, then run the recipe ``recipe_python.yml``:

   .. code-block:: bash

      esmvaltool run examples/recipe_python.yml

   1. Find one example of the file ``settings.yml`` in the ``run`` directory.
   2. Open the file ``settings.yml`` and look at the ``input_files`` list.
      It contains paths to some ``metadata.yml`` files.
      What information do you think is saved in those files?

   .. dropdown:: Answer
      :color: secondary
      :icon: eye

      1. One example of ``settings.yml`` can be found in the directory
         *path_to_recipe_output/run/map/script1/settings.yml*.
      2. The ``metadata.yml`` files hold information about the preprocessed
         data.
         There is one file for each variable having detailed information on
         your data including project (e.g., CMIP6, CMIP7), dataset names
         (e.g., BCC-ESM1, CanESM6-0-MR), variable attributes (e.g.,
         ``standard_name``, ``units``), the preprocessor applied and the time
         range of the data.
         You can use all of this information in your own diagnostic.

Diagnostic shared functions
===========================

Looking at the code in ``diagnostic.py``, we see that ``input_data`` is read
from the ``cfg`` dictionary (line 71).
Now we can group the ``input_data`` according to some criteria such as the
model or experiment.
To do so, ESMValTool provides many functions such as ``select_metadata``
(line 74), ``sorted_metadata`` (line 80), and ``group_metadata`` (line 86).
As you can see in line 9, these functions are imported from
``esmvaltool.diag_scripts.shared``, which means they are shared across several
diagnostic scripts.
A list of available functions and their description can be found in
:ref:`The ESMValTool Diagnostic API reference <api_shared>`.

.. admonition:: Extracting information needed for analyses
   :class: admonition-todo

   We have seen the functions used for selecting, sorting and grouping data in
   the script. What do these functions do?

   .. dropdown:: Answer
      :color: secondary
      :icon: eye

      There is a statement after the use of ``select_metadata``,
      ``sorted_metadata`` and ``group_metadata`` that starts with
      ``logger.info`` (lines 75, 81 and 91).
      These lines print output to the log files.
      In the previous exercise, we ran the recipe ``recipe_python.yml``.
      If you look at the log file
      ``recipe_python_#_#/run/map/script1/log.txt`` in the
      ``esmvaltool_output`` directory, you can see the output from each of
      these functions.
      An example of how the ``group_metadata`` function groups by variable
      groups:

      .. code-block:: text

            ```
            INFO:diagnostic:Example of how to group and sort input data by variable groups from the recipe:
            {'tas': [{'alias': 'CMIP5',
                      'caption': 'Global map of {long_name} in January 2000 according to '
                                 '{dataset}.\n',
                      'dataset': 'bcc-csm1-1',
                      'diagnostic': 'map',
                      'end_year': 2000,
                      'ensemble': 'r1i1p1',
                      'exp': 'historical',
                      'filename': '/path/recipe_python_#_#/preproc/map/tas/
            CMIP5_bcc-csm1-1_Amon_historical_r1i1p1_tas_20000101-20000201.nc',
                      'frequency': 'mon',
                      'institute': ['BCC'],
                      'long_name': 'Near-Surface Air Temperature',
                      'mip': 'Amon',
                      'modeling_realm': ['atmos'],
                      'preprocessor': 'to_degrees_c',
                      'product': ['output1', 'output2'],
                      'project': 'CMIP5',
                      'recipe_dataset_index': 1,
                      'short_name': 'tas',
                      'standard_name': 'air_temperature',
                      'start_year': 2000,
                      'timerange': '2000/P1M',
                      'units': 'degrees_C',
                      'variable_group': 'tas',
                      'version': 'v1'},
                     {'activity': 'CMIP',
                      'alias': 'CMIP6',
                      'caption': 'Global map of {long_name} in January 2000 according to '
                                 '{dataset}.\n',
                      'dataset': 'BCC-ESM1',
                      'diagnostic': 'map',
                      'end_year': 2000,
                      'ensemble': 'r1i1p1f1',
                      'exp': 'historical',
                      'filename': '/path/recipe_python_#_#/preproc/map/tas/
            CMIP6_BCC-ESM1_Amon_historical_r1i1p1f1_tas_gn_20000101-20000201.nc',
                      'frequency': 'mon',
                      'grid': 'gn',
                      'institute': ['BCC'],
                      'long_name': 'Near-Surface Air Temperature',
                      'mip': 'Amon',
                      'modeling_realm': ['atmos'],
                      'preprocessor': 'to_degrees_c',
                      'project': 'CMIP6',
                      'recipe_dataset_index': 0,
                      'short_name': 'tas',
                      'standard_name': 'air_temperature',
                      'start_year': 2000,
                      'timerange': '2000/P1M',
                      'units': 'degrees_C',
                      'variable_group': 'tas',
                      'version': 'v20181214'}]}

      This is how we can access preprocessed data within our diagnostic.

Diagnostic computation
======================

After grouping and selecting data, we can read individual attributes (such as
``filename``) of each item.
Here, we have grouped the input data by variable groups, so we loop over the
variable groups (line 99).
Following this is a call to the function ``compute_diagnostic`` (line 104).
Let's look at the definition of this function in line 46, where the actual
analysis of the data is done.

Note that output from the ESMValCore preprocessor is in the form of NetCDF
files.
Here, ``compute_diagnostic`` uses
`Iris <https://scitools-iris.readthedocs.io/en/latest/index.html>`_ to read
data from a NetCDF file and performs an operation ``squeeze`` to remove any
dimensions of length one.
We can adapt this function to add our own analysis.
As an example, here we calculate the anomaly with respect to the mean of the
data using Iris cubes.
Note that this is not in the original diagnostic, but a suggestion for how to
get started adding code to the existing diagnostic.

.. code-block:: python

   def compute_diagnostic(filename):
       """Compute an example diagnostic."""
       logger.debug("Loading %s", filename)
       cube = iris.load_cube(filename)

       logger.debug("Running example computation")
       cube = iris.util.squeeze(cube)

       # Subtract the mean of the data
       cube.data = cube.core_data() - cube.core_data().mean()
       return cube

.. admonition:: Iris cubes
   :class: note

   Iris reads data from NetCDF files into data structures called
   `cubes <https://scitools-iris.readthedocs.io/en/latest/userguide/iris_cubes.html>`_.
   The data in these cubes can be modified, combined with other cubes' data or
   plotted.

.. admonition:: Reading data using xarray
   :class: admonition-todo

   Alternatively, you can use `xarray <https://docs.xarray.dev/en/stable/>`_
   to read the data instead of Iris.

   .. dropdown:: Answer
      :color: secondary
      :icon: eye

      First, import the ``xarray`` package at the top of the script:

      .. code-block:: python

         import xarray as xr

      Then, change ``compute_diagnostic`` to:

      .. code-block:: python

         def compute_diagnostic(filename):
             """Compute an example diagnostic."""
             logger.debug("Loading %s", filename)
             dataset = xr.open_dataset(filename)

             # Do your analyses on the data here

             return dataset

      Caution: if you read data using xarray, keep in mind to change the other
      functions in the diagnostic accordingly, since they currently deal with
      Iris cubes.

.. admonition:: Reading data using the netCDF4 package
   :class: admonition-todo

   Yet another option to read the NetCDF file data is to use the
   `netCDF4 Python interface <https://unidata.github.io/netcdf4-python/>`_
   to the netCDF C library.

   .. dropdown:: Answer
      :color: secondary
      :icon: eye

      First, import the ``netCDF4`` package at the top of the script:

      .. code-block:: python

         import netCDF4

      Then, change ``compute_diagnostic`` to:

      .. code-block:: python

         def compute_diagnostic(filename):
             """Compute an example diagnostic."""
             logger.debug("Loading %s", filename)
             nc_data = netCDF4.Dataset(filename, "r")

             # Do your analyses on the data here

             return nc_data

      Caution: if you read data using netCDF4, keep in mind to change the other
      functions in the diagnostic accordingly, since they currently deal with
      Iris cubes.

Diagnostic output
=================

Plotting the output
-------------------

Often, the end product of a diagnostic script is a plot or figure.
The Iris cube returned from the ``compute_diagnostic`` function (line 104) is
passed to the ``plot_diagnostic`` function (line 115).
Let's have a look at the definition of this function in line 56.
This is where we would plug in our plotting routine in the diagnostic script.

More specifically, the ``quickplot`` function (line 63) can be replaced with
the function of our choice.
As can be seen, this function uses ``**cfg["quickplot"]`` as an input
argument.
If you look at the diagnostic section in the recipe ``recipe_python.yml``, you
see that ``quickplot`` is a key there:

.. code-block:: yaml

   script1:
     script: examples/diagnostic.py
     quickplot:
       plot_type: pcolormesh
       cmap: RdYlBu_r

This way, we can pass arguments such as the type of plot (``pcolormesh``) and
the colormap (``cmap: RdYlBu_r``) from the recipe to the ``quickplot`` function
in the diagnostic.

.. admonition:: Passing arguments from the recipe to the diagnostic
   :class: admonition-todo

   Change the type of the plot and its colormap and inspect the output figure.

   .. dropdown:: Answer
      :color: secondary
      :icon: eye

      In the recipe ``recipe_python.yml``, you could change ``plot_type`` and
      ``cmap``.
      As an example, we choose ``plot_type: pcolor`` and ``cmap: BuGn``:

      .. code-block:: yaml

         script1:
           script: examples/diagnostic.py
           quickplot:
             plot_type: pcolor
             cmap: BuGn

      The plot can be found in *path_to_recipe_output/plots/map/script1/*.

.. admonition:: ESMValTool gallery
   :class: note

   ESMValTool makes it possible to produce a wide array of plots and figures
   as seen in the :doc:`gallery </gallery>`.

Saving the output
-----------------

In our example, the function ``save_data`` in line 59 is used to save the Iris
cube.
The saved files can be found under the ``work`` directory in ``.nc`` format.
There is also the function ``save_figure`` in line 65 to save the plots under
the ``plots`` directory in ``.png`` format (or the preferred format specified
in your configuration settings).
Again, you may choose your own method of saving the output.

Recording the provenance
------------------------

When developing a diagnostic script, it is good practice to record provenance.
To do so, we use the function ``get_provenance_record`` (line 111).
Let us have a look at the definition of this function in line 22, where we
describe the diagnostic data and plot.
Using the dictionary ``record``, it is possible to add custom provenance to
our diagnostics output.
Provenance is stored in the `W3C PROV XML <https://www.w3.org/TR/prov-xml/>`_
format and also in an *SVG* file under the ``work`` and ``plots`` directories.
For more information, see :ref:`recording-provenance`.

Congratulations!
----------------

You now know the basic diagnostic script structure and some available tools for
putting together your own diagnostics.
Have a look at existing recipes and diagnostics in the repository for more
examples of functions you can use in your diagnostics!

.. admonition:: Key points
   :class: important

   * ESMValTool provides helper functions to interface a Python diagnostic
     script with preprocessor output.
   * Existing diagnostics can be used as templates and modified to write new
     diagnostics.
   * Helper functions can be imported from ``esmvaltool.diag_scripts.shared``
     and used in your own diagnostic script.
