.. _section-build-source:

====================
Building from source
====================

This is a short guide on how to build the Sage from source using Meson.

Walkthrough
===========

.. note::

    If you have previously build Sage in-place, you first have to delete the
    already compiled files, e.g. with ``shopt -s globstar`` followed by
    ``rm src/**/*.so`` or ``for f in src/**/*.so ; do mv "$f" "$f.old"; done``.
    Moreover, remove the old generated files with
    ``find src/sage/ext/interpreters -type f ! -name 'meson.build' -delete``.
    Also uninstall the 'old' sage packages with ``pip uninstall sage-conf sage-setup sagemath-standard``.

Sage relies on a number of external libraries, which have to be installed
before building. For development, we recommend using Pixi to install them
from conda-forge. You can also use your system package manager.

Using Pixi (recommended)
~~~~~~~~~~~~~~~~~~~~~~~~

After installing Pixi and cloning the Sage repository, run these commands
from the checkout:

.. code-block:: console

    $ pixi install --locked
    $ pixi run build
    $ pixi run sage

See :ref:`sec-installation-pixi` for platform prerequisites, testing,
selecting a Python version, and updating dependencies.

To rebuild the documentation after editing it, see
:ref:`Building the manuals <section-building-manuals>` in the Sage Developer's
Guide.

.. _system_package_manager:

Using the system package manager
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

You can also install the dependencies via your system package manager.
Note, however, that not all dependencies may be available for your system,
and that the versions may be outdated.
In this case, Meson will try to build certain dependencies from source,
or it will fail with an error message.
In this case, you can either install the missing dependencies manually,
or use Conda to install them.

Depending on your distribution, install the following packages:

.. tab:: Debian/Ubuntu

    Not yet (fully) supported.

.. tab:: Fedora

    At least Fedora 41 is required.

   .. literalinclude:: fedora.txt
      :language: console

.. tab:: Arch Linux

   .. literalinclude:: arch.txt
      :language: console

.. tab:: OpenSUSE

   .. literalinclude:: opensuse.txt
      :language: console

.. tab:: Void Linux

   .. literalinclude:: void.txt
      :language: console

.. tab:: Homebrew (Linux and macOS)

    The community formula ``dimpase/tap/sagemath-deps`` provides the build
    dependencies. Follow :ref:`sec-homebrew-source` for the complete build
    commands using this formula.

In the case that you want to install some dependencies manually, set the
correct environment variables to point to the installed libraries:

  .. code-block:: console

    $ export C_INCLUDE_PATH=$C_INCLUDE_PATH:/your/path/to/include
    $ export CPLUS_INCLUDE_PATH=$CPLUS_INCLUDE_PATH:/your/path/to/include
    $ export LIBRARY_PATH=$LIBRARY_PATH:/your/path/to/lib

We also recommend to install the Python package manager
`uv <https://docs.astral.sh/uv/getting-started/installation/>`_.

To compile and install Sage in editable install, then just use:

  .. code-block:: console

    $ uv sync --frozen --inexact --no-install-project
    $ uv sync --frozen --inexact --no-build-isolation

You can then start Sage from the command line with ``./sage``
or run the tests with ``./sage -t``.

Remarks
~~~~~~~

.. note::

    By using ``pip install --editable`` in the above steps, the Sage library
    is installed in editable mode. This means that when you only edit source
    files, there is no need to rebuild the library; it suffices to restart Sage.
    Note that this even works when you edit Cython files (they will be recompiled
    automatically), so you no longer need to manually compile after editing Cython
    files.

.. note::

  Note that ``make`` is not used at all, nor is ``configure``.
  This means that any Sage-the-distribution commands such as ``sage -i``
  will not work.

.. note::

  By default, Meson will automatically determine the number of jobs to
  run in parallel based on the number of CPU available. This can be adjusted
  by passing ``--config-settings=compile-args=-jN`` to ``pip install``.

  If you don't need to build the documentation, pass
  ``--config-settings=setup-args=-Dbuild-docs=false`` to ``pip install``
  to speed up the target generation step.

  The parameter ``setup-args`` etc. are documented in
  `<https://mesonbuild.com/meson-python/how-to-guides/config-settings.html>`_.
  ``setup-args`` are passed to ``meson``, effect ``compile-args``
  are passed to ``ninja``.

  ``--verbose`` can be passed to ``pip install``, then the meson commands
  internally used by pip will be printed out.

.. _section-meson-build-directory:

Background information
======================

Under the hood, pip invokes meson to configure and build the project.
We can also use meson directly as follows.

To configure the project, we need to run the following command:

.. code-block:: console

    $ meson setup builddir

This will create a build directory ``builddir`` that will hold the
build artifacts. Certain options are configurable at build time. The
easiest way to obtain an overview of these options is by using ``meson
configure``:

  .. code-block:: console

      $ meson configure builddir

This command should display the available options and their associated
values. The section titled "Project options" contains the options that
are unique to SageMath. To change the value of an option, the flag
``-Doption=value`` can be passed to ``meson setup``. For example, if
you don't want to build the HTML documentation, you might use

.. code-block:: console

    $ meson setup -Dbuild-docs=false builddir

If pip is used as above with ``--editable``, ``builddir`` is set to be
``build/cp[Python major version][Python minor version]``, such as
``build/cp313``. The Pixi build task instead uses ``sage-build`` inside the
selected environment, such as ``.pixi/envs/default/sage-build``; substitute
that path for ``builddir`` in these commands and run them with ``pixi run``.

To compile the project, run the following command:

.. code-block:: console

    $ meson compile -C builddir

On Windows, you may encounter a linker error related to a missing
``python_d.lib`` file. This typically indicates that your Python interpreter is
not a debug build. To resolve this, it is recommended to use a release build
by adding ``-Dbuildtype=release`` to the ``meson setup`` command, or
alternatively, use a debug build of the Python interpreter.

Installing is done with the following command:

.. code-block:: console

    $ meson install -C builddir

This will install the project to currently active Python environment,
or to the system Python environment if no environment is active.
When editable install is used, it is not necessary to reinstall after each
compilation.

.. note::

  If you want to install the project to a different directory, you can specify
  the ``--prefix`` option when running the ``meson setup`` command:

  .. code-block:: console

      $ meson setup builddir --prefix=/desired/install/path -Dpython.install_env=prefix

  This will then install in the directory specified by ``--prefix``,
  in particular the root folder will be be installed to
  ``/desired/install/path/lib/python3.13/site-packages/sage``.
  Usually, this directory is not on your Python path, so you have to use:

  .. code-block:: console

          $ PYTHONPATH=/desired/install/path ./sage

  Alternatively, we can still use pip to install:

  .. code-block:: console

    $ pip install --no-build-isolation --config-settings=builddir=builddir --editable .

.. literalinclude:: homebrew-optional.txt
   :language: console

.. tip::

  Package maintainers may want to specify further build options or need
  to install to a different directory than the install prefix.
  Both are supported naturally by Meson:

    .. code-block:: console

        $ meson setup builddir --prefix=/usr --libdir=... -Dcpp_args=...
        $ meson compile -C builddir
        $ DESTDIR=/path/to/staging/root meson install -C builddir

  SageMath's automatic feature detection (based on the packages that
  happen to be installed at build time) can be disabled in favor of
  explicit configuration by passing ``-Dauto_features=disabled`` to
  ``meson setup``. Afterwards, individual features must be enabled
  explicitly. You can obtain a list of valid feature names through
  ``meson configure``.

  By default, meson may fall back to bundled versions of certain
  subprojects known as `wrap dependencies
  <https://mesonbuild.com/Wrap-dependency-system-manual.html>`_.
  Maintainers will typically want to disable this behavior as well
  to ensure that the system dependencies are used. This can be
  achieved with the `--wrap-mode flag
  <https://mesonbuild.com/Subprojects.html#commandline-options>`_

  With the `default <https://mesonbuild.com/Running-Meson.html#installing>`_ prefix
  being ``/usr/local``, it may then install to
  ``$DESTDIR/usr/local/lib/python3.13/site-packages/sage``.

  See `Meson's quick guide <https://mesonbuild.com/Quick-guide.html#using-meson-as-a-distro-packager>`_
  and `Meson's install guide <https://mesonbuild.com/Installing.html#destdir-support>`_
  for more information.

Miscellaneous tips
==================

The environment variable ``MESONPY_EDITABLE_VERBOSE=1`` can be set while running ``./sage``,
so that when Cython files are recompiled a message is printed out.
See `<https://mesonbuild.com/meson-python/how-to-guides/editable-installs.html#verbose-mode>`_.

If a new ``.pyx`` file is added, it need to be added to ``meson.build`` file in
the containing directory.

Unlike the ``make``-based build system which relies on header comments
``# distutils: language = c++`` to determine whether C++ should be used,
Meson-based build system requires specifying
``override_options: ['cython_language=cpp']`` in the ``meson.build`` file.
Similarly, dependencies need to be specified by ``dependencies: [...]``.
