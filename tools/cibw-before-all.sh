#!/usr/bin/env bash

# This script is run from the root of the Sage source tree before cibuildwheel starts building any wheels.

# Exit on error
set -e

export PATH=$(pwd)/build/bin:$PATH
SYSTEM=$(sage-guess-package-system)

if [ "$SYSTEM" = "homebrew" ]; then
    source .homebrew-build-env
fi

eval $(build/bin/sage-print-system-package-command $SYSTEM "$@" update)
eval $(build/bin/sage-print-system-package-command $SYSTEM --yes --no-install-recommends --spkg install _bootstrap _prereq)
./bootstrap

# "configure" needs a Python version supported by Sage, this Python is only used to build the dependencies
if [ "$SYSTEM" = "homebrew" ]; then
    # Some formulae depend on the core "pari", which conflicts with the one from
    # the tap. Installing the latter first satisfies this dependency.
    brew install dimpase/tap/pari python@3.13
    PYTHON="$(brew --prefix python@3.13)/bin/python3.13"
else
    PYTHON=/opt/python/cp313-cp313/bin/python3
fi
"$PYTHON" -m pip install --break-system-packages setuptools

# Make sure Meson finds the above Python version also via pkg-config
export PKG_CONFIG_PATH="$("$PYTHON" -c 'import sysconfig; print(sysconfig.get_config_var("LIBPC"))'):$PKG_CONFIG_PATH"

eval $(build/bin/sage-print-system-package-command $SYSTEM --yes --no-install-recommends --ignore-missing install $(build/bin/sage-get-system-packages $SYSTEM $(build/bin/sage-package list :standard:)))
./configure --enable-build-as-root --with-python="$PYTHON"
export MAKE="make -j8"
make sagelib-build-deps
