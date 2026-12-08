.. _episode_8_development:

*************************************
Development and contribution
*************************************

.. admonition:: Overview
   :class: note

   .. grid:: 2
      :gutter: 1
      :margin: 3 3 0 5

      .. grid-item-card:: Timings
         :columns: 12

         * Teaching: 10 min
         * Exercises: 20 min

      .. grid-item-card:: Questions

         * What is a development installation?
         * How can I test new or improved code?
         * How can I incorporate my contributions into ESMValTool?

      .. grid-item-card:: Objectives

         * Execute a successful ESMValTool installation from the source code.
         * Contribute to ESMValTool development.

      .. grid-item-card:: Compatibility
         :columns: 12

         ESMValTool v2.16.0


We now know how ESMValTool works, but how do we develop it?
ESMValTool is an open-source project in ESMValGroup.
We can contribute to its development by:

* a new or updated recipe, see the episode
  :doc:`episode_7_preprocessor`
* a new or updated diagnostic script, see the episode
  :doc:`episode_9_diagnostics`
* a new or updated CMORizer script, see the episode
  :doc:`episode_10_cmorization`
* helping with the review process of pull requests, see the ESMValTool
  documentation on :doc:`/community/review`

In this episode, we first show how to set up a development installation of
ESMValTool so you can make changes or additions.
We then explain how you can contribute these changes to the community.

.. admonition:: Git knowledge
   :class: note

   For this episode, you need some knowledge of `Git <https://git-scm.com/>`_.
   You can refresh your knowledge in the corresponding
   `Git Carpentries course <http://swcarpentry.github.io/git-novice/>`_.


Development installation
========================

We will explore how ESMValTool can be installed in ``develop`` mode.
Even if you are not collaborating with the community, this installation is
needed to run your new code with ESMValTool.
Let's get started.

1 Source code
-------------

The ESMValTool source code is available in a public GitHub repository:
https://github.com/ESMValGroup/ESMValTool.
To obtain the code, there are two options:

1. Download the code from the repository.
   A ZIP file called ``ESMValTool-main.zip`` is downloaded.
   To continue the installation, unzip the file, move to the
   ``ESMValTool-main`` directory and then follow the sequence of steps
   starting from the section on **2 ESMValTool installation** below.
2. Clone the repository if you want to contribute to the ESMValTool
   development:

   .. code-block:: bash

      git clone https://github.com/ESMValGroup/ESMValTool.git

This command will ask for your GitHub username and a personal **token** as
password.
Please follow the instructions on
`GitHub token authentication requirements
<https://docs.github.com/en/authentication/keeping-your-account-and-data-secure/managing-your-personal-access-tokens>`_
to create a personal access token.
Alternatively, you can `generate a new SSH key
<https://docs.github.com/en/authentication/connecting-to-github-with-ssh/generating-a-new-ssh-key-and-adding-it-to-the-ssh-agent>`_
and `add it to your GitHub account
<https://docs.github.com/en/authentication/connecting-to-github-with-ssh/adding-a-new-ssh-key-to-your-github-account>`_.
After the authentication, the output might look like:

.. code-block:: text

   Cloning into 'ESMValTool'...
   remote: Enumerating objects: 163, done.
   remote: Counting objects: 100% (163/163), done.
   remote: Compressing objects: 100% (125/125), done.
   remote: Total 95049 (delta 84), reused 76 (delta 30), pack-reused 94886
   Receiving objects: 100% (95049/95049), 175.16 MiB | 5.48 MiB/s, done.
   Resolving deltas: 100% (68808/68808), done.

Now, a folder called ``ESMValTool`` has been created in your working
directory.
This folder contains the source code of the tool.
To continue the installation, we move into the ``ESMValTool`` directory:

.. code-block:: bash

   cd ESMValTool

Note that the ``main`` branch is checked out by default.
We can see this if we run:

.. code-block:: bash

   git status

.. code-block:: text

   On branch main
   Your branch is up to date with 'origin/main'.

   nothing to commit, working tree clean

2 ESMValTool installation
-------------------------

It is recommended to use `pixi <https://pixi.prefix.dev/>`_ to manage the
ESMValTool dependencies.
There are different ways to install pixi, which you can find on the
`pixi installation instructions
<https://pixi.prefix.dev/latest/installation/>`_ website.
One way to install pixi is, for example:

.. code-block:: bash

   curl -fsSL https://pixi.sh/install.sh | sh

After installing pixi, run the following command to install all of the
required dependencies for running and developing Python diagnostics:

.. code-block:: bash

   pixi shell --frozen

Using the ``--frozen`` flag instructs pixi to use the versions of the packages
listed in the ``pixi.lock`` file.
Using this option makes all pixi commands run faster and makes your analyses
more reproducible.

As we want to add new code later in this episode, we install ``pre-commit``.
This makes sure that our changes are formatted correctly when we commit them:

.. code-block:: bash

   pre-commit install

To check if the installation works properly, we run ESMValTool with:

.. code-block:: bash

   esmvaltool --help

If the installation is successful, ESMValTool prints a help message to the
console.

Further information and instructions on using pixi can be found in the
:ref:`ESMValTool documentation <install_from_source>`.
If you need to exit the pixi environment, run ``exit`` or press ``Ctrl+D``.

3 Updating ESMValTool
---------------------

The ``main`` branch has the latest features of ESMValTool.
Please make sure that the source code on your machine is up to date.
If you obtained the source code using ``git clone`` as explained in section
**1 Source code**, you can run ``git pull`` to update it.
Your ESMValTool installation is then updated with the changes from the
``main`` branch.


Contribution
============

We have seen how to install ESMValTool in ``develop`` mode.
Now, we try to contribute to its development.
We first discuss our ideas in an
`issue <https://github.com/ESMValGroup/ESMValTool/issues>`_
in the ESMValTool repository.
This can avoid disappointment at a later stage, for example,
if more people are doing the same thing.
It also gives other people an early opportunity to provide input and
suggestions, which results in more valuable contributions.

Then, we create a new ``branch`` locally and start developing new code.
To create a new branch:

.. code-block:: bash

   git checkout -b your_branch_name

If needed, a link to a Git tutorial can be found in :doc:`tutorial_setup`.

Once our development is finished, we can open a ``pull request``.
To this end, we encourage you to join the ESMValTool development team.

For more extensive documentation on contributing code, including a section on
the :ref:`GitHub workflow <git-repository>`, please see the
:ref:`Contributing code and documentation <contributing_code_docs>` section
in the ESMValTool documentation.

Review process
--------------

The pull request will be tested, discussed and merged as part of the
**review process**.
The process will take some effort and time to learn.
However, a few (command line) tools can get you a long way,
and we will cover those essentials in the next sections.

.. admonition:: Tip
   :class: note

   We encourage you to keep pull requests small.
   Reviewing small incremental changes is more efficient.

Working example
---------------

We saw the 'warming stripes' diagnostic in the episode
:doc:`episode_7_preprocessor`.
Imagine the following task: you want to contribute the warming stripes recipe
and diagnostic to ESMValTool.
You have to add the diagnostic script
:download:`warming_stripes.py <files/warming_stripes.py>` and the recipe
:download:`recipe_warming_stripes.yml <files/recipe_warming_stripes.yml>`
to their locations in the ESMValTool directory.
After these changes, you should also check if everything works fine.
This is where we take advantage of the tools that are introduced below.

Let's get started.
Note that since this is an exercise to get familiar with the development and
contribution process, we will not create a GitHub issue at this time but
proceed as though it has been done.

Check code quality
------------------

We aim to adhere to best practices and coding standards.
There are several tools that check our code against those standards, such as:

* `ruff <https://docs.astral.sh/ruff/>`_ for checking against style guides and
  for consistent formatting and sorting of imports
* `yamllint <https://yamllint.readthedocs.io/en/stable/>`_ to ensure there
  are no syntax errors in our recipes and config files
* `lintr <https://github.com/jimhester/lintr>`_ for diagnostic scripts
  written in R
* `codespell <https://pypi.org/project/codespell/>`_ to check spelling

The good news is that ``pre-commit``, which we already installed earlier, is a
command line tool that runs all of those checks.
It also fixes some of the errors.
To explore other tools, have a look at the ESMValTool documentation on
:ref:`code quality <code_quality>`.

.. admonition:: Using pre-commit
   :class: admonition-todo

   Let's check out our local branch and add the script
   :download:`warming_stripes.py <files/warming_stripes.py>` to the
   ``esmvaltool/diag_scripts`` directory:

   .. code-block:: bash

      cd ESMValTool
      git checkout your_branch_name
      cp path_of_warming_stripes.py esmvaltool/diag_scripts/

   By default, ``pre-commit`` only runs on the files that have been staged in
   Git:

   .. code-block:: bash

      git status
      git add esmvaltool/diag_scripts/warming_stripes.py
      pre-commit run --files esmvaltool/diag_scripts/warming_stripes.py

   Inspect the output of ``pre-commit`` and fix the remaining errors.

   .. dropdown:: Solution
      :color: secondary
      :icon: eye

      The tail of the output of ``pre-commit`` might look like this
      (the exact hooks and messages depend on the ESMValTool version):

      .. code-block:: text

         Check for added large files..............................................Passed
         Check python ast.........................................................Passed
         Check for case conflicts.................................................Passed
         Check for merge conflicts................................................Passed
         Debug Statements (Python)................................................Passed
         Fix End of Files.........................................................Passed
         Trim Trailing Whitespace.................................................Passed
         yamllint.............................................(no files to check)Skipped
         nclcodestyle.........................................(no files to check)Skipped
         style-files..........................................(no files to check)Skipped
         lintr................................................(no files to check)Skipped
         codespell................................................................Passed
         isort....................................................................Passed
         yapf.....................................................................Passed
         docformatter.............................................................Failed
         - hook id: docformatter
         - files were modified by this hook
         flake8...................................................................Failed
         - hook id: flake8
         - exit code: 1

         esmvaltool/diag_scripts/warming_stripes.py:20:5:
         F841 local variable 'nx' is assigned to but never used

      As can be seen above, there are two ``Failed`` checks:

      1. ``docformatter``: it is mentioned that "files were modified by this
         hook".
         We run ``git diff`` to see the modifications.
         The output includes the following:

         .. code-block:: diff

            +in the form of the popular warming stripes figure by Ed Hawkins."""

         The closing ``"""`` of the docstring has been moved by one line.
         Shifting it to the next line should fix this error.

      2. ``flake8``: the error message is about an unused local variable
         ``nx``.
         We should check our code regarding the usage of ``nx``.
         For now, let's assume that it was added by mistake and remove it.
         Note that you have to run ``git add`` again to re-stage the file.
         Then rerun ``pre-commit`` and check that it passes.

Run unit tests
--------------

The previous section introduced some tools to check code style and quality.
However, they cannot determine whether or not our code gives the right answer.
To achieve that, we need to write and run tests for widely used functions.
ESMValTool comes with many tests that are in the folder ``tests``.

To run the tests, first we make sure that the working directory is
``ESMValTool`` and our local branch is checked out.
Then, we can run the tests using ``pytest`` locally:

.. code-block:: bash

   pytest

Tests will also be run automatically by the continuous integration (CI)
service when you submit a pull request.

.. admonition:: Running tests
   :class: admonition-todo

   Make sure our local branch is checked out and add the recipe
   :download:`recipe_warming_stripes.yml <files/recipe_warming_stripes.yml>`
   to the ``esmvaltool/recipes`` directory:

   .. code-block:: bash

      cp path_of_recipe_warming_stripes.yml esmvaltool/recipes/

   Run ``pytest`` and inspect the results; this might take a few minutes.
   If a test fails, try to fix it.

   .. dropdown:: Solution
      :color: secondary
      :icon: eye

      Run:

      .. code-block:: bash

         pytest

      When ``pytest`` has finished, you can inspect the test reports that are
      printed in the console.
      Have a look at the second section of the report, ``FAILURES``:

      .. code-block:: text

         ================================ FAILURES ==========================================
         ______________ test_recipe_valid[recipe_warming_stripes.yml] ______________

      The test message shows that the recipe ``recipe_warming_stripes.yml`` is
      not a valid recipe.
      Look for a line that starts with an ``E`` in the rest of the message:

      .. code-block:: text

         E           esmvalcore._task.DiagnosticError: Cannot execute script
         '~/esmvaltool_tutorial/warming_stripes.py' (~/esmvaltool_tutorial/warming_stripes.py):
         file does not exist.

      To fix the recipe, we need to change the path of the diagnostic script to
      ``warming_stripes.py``:

      .. code-block:: yaml

         scripts:
           warming_stripes_script:
             script: warming_stripes.py

      For details, see the episode :doc:`episode_9_diagnostics`.

Build documentation
-------------------

When we add or update code, we also update its corresponding documentation.
The ESMValTool documentation is available on
`docs.esmvaltool.org <https://docs.esmvaltool.org/en/latest/index.html>`_.
The source files are located in ``ESMValTool/doc/sphinx/source/``.

To build the documentation locally, first we make sure that the working
directory is ``ESMValTool`` and our local branch is checked out.
Then, we run:

.. code-block:: bash

   sphinx-build -Ea doc/sphinx/source/ doc/sphinx/build/

Similar to code, documentation should be well written and adhere to standards.
If the documentation is built properly, the previous command prints a message
to the console:

.. code-block:: text

   build succeeded.

   The HTML pages are in doc/sphinx/build.

The main page of the documentation has been built into ``index.html``
in the ``doc/sphinx/build/`` directory.
To preview this page locally, we open the file in a web browser:

.. code-block:: bash

   xdg-open doc/sphinx/build/index.html

.. admonition:: Creating documentation
   :class: admonition-todo

   In the previous exercises, we added the recipe
   :download:`recipe_warming_stripes.yml <files/recipe_warming_stripes.yml>`
   to ESMValTool.
   Now, we create a documentation file ``recipe_warming_stripes.rst`` for this
   recipe:

   .. code-block:: bash

      nano doc/sphinx/source/recipes/recipe_warming_stripes.rst

   Add a reference, i.e. ``.. _recipe_warming_stripes:``, a section title
   and some text about the recipe like:

   .. code-block:: rst

      .. _recipe_warming_stripes:

      Reproducing Ed Hawkins' warming stripes visualization
      ======================================================

      This recipe produces warming stripes plots.

   Save and close the file.
   We can think of this file as one page of a book.
   Examples of documentation pages can be found in the folder
   ``ESMValTool/doc/sphinx/source/recipes``.
   Then, we need to decide where this page should be located inside the book.
   The table of contents is defined by ``index.rst``.
   Let's have a look at its content:

   .. code-block:: bash

      nano doc/sphinx/source/recipes/index.rst

   Add the recipe name, i.e. ``recipe_warming_stripes``, to the section
   ``Other`` in this file and preview the recipe documentation page locally.

   .. dropdown:: Solution
      :color: secondary
      :icon: eye

      First, we add the recipe name ``recipe_warming_stripes`` to the section
      ``Other``:

      .. code-block:: rst

         Other
         ^^^^^
         .. toctree::
            :maxdepth: 1
            ...
            ...
            recipe_warming_stripes

      Then, we build and preview the documentation page:

      .. code-block:: bash

         sphinx-build -Ea doc/sphinx/source/ doc/sphinx/build/
         xdg-open doc/sphinx/build/recipes/recipe_warming_stripes.html


Congratulations!
================

You are now ready to make a pull request.

However, we kindly ask that you hold off for now, since this would create
(unnecessary) additional workload for the ESMValTool Development Team.
We appreciate your thoughtful consideration and look forward to receiving
your personal contributions in the future.

.. admonition:: Key points
   :class: important

   * A development installation is needed if you want to incorporate your code
     into ESMValTool.
   * Contributions include adding a new or improved script or helping with a
     review process.
   * There are several tools to help improve the quality of your code.
   * It is possible to run tests on your machine.
   * You can preview documentation pages locally.
