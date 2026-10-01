#*****************************************************************************
#       Copyright (C) 2005-2007 William Stein
#                     2009-2011 David Kirkby
#                     2012-2015 Volker Braun
#                     2012-2019 Jeroen Demeyer
#                     2014-2017 François Bissey
#                     2016-2022 Matthias Koeppe
#                     2017-2018 Erik M. Bray
#                     2018-2026 Dima Pasechnik
#                     2020      Jonathan Kliem
#                     2021-2023 Michael Orlitzky
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 2 of the License, or
# (at your option) any later version.
#                  http://www.gnu.org/licenses/
#*****************************************************************************

dnl If you are going to update this, please stick the recommended layout
dnl in the autoconf manual - i.e.

dnl First check for programs
dnl Next check for libraries
dnl Next check for header files
dnl Next check for types
dnl Next check for structures
dnl Next check compiler characteristics
dnl Next check for library functions
dnl Next check for system services

dnl Older versions do not support $GFC
AC_PREREQ([2.69])

AC_DEFUN([SAGE_VERSION], m4_esyscmd_s([. src/bin/sage-version.sh && echo $SAGE_VERSION]))
AC_INIT([Sage], SAGE_VERSION, [sage-devel@googlegroups.com])


AC_COPYRIGHT([GPL version 3])
AC_CONFIG_SRCDIR([configure.ac])
AC_CONFIG_AUX_DIR([config])

dnl This is the hierarchy where everything gets installed (SAGE_LOCAL).
dnl By default, it is the subdirectory local, but the user
dnl can override it by supplying --prefix=....
AC_PREFIX_DEFAULT(`pwd -P`/local)

dnl We don't really use automake, but configure needs aclocal and the
dnl automake library files (like config.guess).
AM_INIT_AUTOMAKE([1.9.6 foreign])

# Allow "configure --disable-maintainer-mode" to disable timestamp checking
AM_MAINTAINER_MODE([enable])

dnl Make sure the path to our own m4 macros is always properly set
dnl and doesn't depend on how autoconf is called.
AC_CONFIG_MACRO_DIR([m4])

dnl The AC_LIB_RPATH macro comes from a Gnulib-provided file in m4/.
dnl It defines, among other things, the $acl_shlibext variable that
dnl contains the shared library extension for this system. We already use the
dnl AM_ICONV macro from the same source (which ultimately calls AC_LIB_RPATH), and we
dnl avoid involving libtool by using it to get the shared library extension.
AC_LIB_RPATH
AC_SUBST(SHLIBEXT, "${acl_shlibext}")

########################################################################
# Set various environment variables (needed at configure time)
########################################################################

# Assume current directory is SAGE_ROOT.
SAGE_ROOT=`pwd -P`
AC_SUBST(SAGE_ROOT)

SAGE_LOCAL="$prefix"
# The following line is necessary because the code below
# inspects stuff in the installation prefix at configure time.
# This is nonstandard.
if test "$SAGE_LOCAL" = NONE; then
    SAGE_LOCAL=local
    SAGE_VENV_AUTO=yes
    if test -x "$SAGE_LOCAL"/bin/python3; then
        AC_ARG_ENABLE([python-in-sage-local-check],
           [AS_HELP_STRING([--disable-python-in-sage-local-check],
             [do not fail the build if Python3 found in SAGE_LOCAL])],
           [enable_python_in_sage_local_check=$enableval],
           [enable_python_in_sage_local_check=yes])
        # Incremental build with an existing installation of python3 spkg
        if test "$enable_python_in_sage_local_check" = yes; then
           AC_MSG_ERROR([A stale Python3 found in SAGE_LOCAL. Please remove local/ and try again. Otherwise, run configure with --disable-python-in-sage-local-check])
	fi
    fi
else
    SAGE_VENV_AUTO=no
fi
SAGE_SRC="$SAGE_ROOT/src"

AC_ARG_WITH([sage-venv],
            [AS_HELP_STRING([--with-sage-venv={auto (default),yes,no,SAGE_VENV}],
                            [put Python packages into an installation hierarchy separate from prefix])],
            [SAGE_VENV="$withval"],
            [SAGE_VENV="auto"])
AC_SUBST([SAGE_VENV])

AC_SUBST([SAGE_DOCS], ['${SAGE_LOCAL}'])dnl Quoted so that it is resolved at build time by shell/Makefile

#---------------------------------------------------------

# Check for systems where Meson build is recommended
AC_ARG_ENABLE([meson-check],
  [AS_HELP_STRING([--disable-meson-check],
    [do not fail the build if running on systems where Meson is preferred])],
  [enable_meson_check=$enableval],
  [enable_meson_check=yes])

if test "$enable_meson_check" != no; then
  AC_MSG_CHECKING([for Arch Linux])
  if grep -qi 'arch' /etc/os-release 2>/dev/null || test -f /etc/arch-release; then
    AC_MSG_RESULT([yes])
    AC_MSG_ERROR([Building on Arch Linux using make is not recommended. Please use Meson as described at https://doc.sagemath.org/html/en/installation/source.html. Use --disable-meson-check to override.])
  else
    AC_MSG_RESULT([no])
  fi
fi

AC_ARG_ENABLE([build-as-root],
              [AS_HELP_STRING([--enable-build-as-root],
                              [allow building Sage as root (for use in containers)])],
              [enable_build_as_root=$enableval],
              [enable_build_as_root=no])
if test "$enable_build_as_root" != yes; then
   AX_CHECK_ROOT([AC_MSG_ERROR([You cannot build Sage as root, switch to an unprivileged user.  (If building in a container, use --enable-build-as-root.)])], [])
fi

AC_ARG_ENABLE([fat-binary],
              [AS_HELP_STRING([--enable-fat-binary],
                              [build binaries that will run on the widest range of target CPUs (but not relocatable)])],
              [AC_SUBST(SAGE_FAT_BINARY, "yes")],
              [])

AC_ARG_VAR(SAGE_FAT_BINARY, set to "yes" to build binaries that will run on the widest range of target CPUs (but not relocatable))

AC_ARG_ENABLE([debug],
              [AS_HELP_STRING([--enable-debug={no|symbols|yes}],
                              [controls debugging support: "no" debugging; debugging "symbols" (default); build debug version ("yes")])],
              [AC_SUBST(SAGE_DEBUG, $enableval)],
              [])

AC_ARG_VAR(SAGE_DEBUG, controls debugging support: "no" debugging; debugging "symbols" (default); build debug version ("yes"))

AC_ARG_ENABLE([editable],
              [AS_HELP_STRING([--disable-editable],
                              [do not use an editable install of the Sage library: changes to Python files will require "sage -b" to rebuild the Sage library])],
              [AC_SUBST([SAGE_EDITABLE], [$enableval])],
              [AC_SUBST([SAGE_EDITABLE], [yes])])

AC_ARG_ENABLE([wheels],
              [AS_HELP_STRING([--enable-wheels],
                              [build wheels for the Sage library and update them on "sage -b"; if disabled, use "make wheels" to build wheels])],
              [dnl
                 AS_VAR_IF([SAGE_EDITABLE], [yes], [dnl
                 ], [dnl
                   AC_MSG_NOTICE([direct installation of the Sage library (--disable-editable --disable-wheels) is no longer supported; ignoring --disable-wheels])
                 ])
                 AC_SUBST([SAGE_WHEELS], [$enableval])
              ], [dnl
                 AS_VAR_IF([SAGE_EDITABLE], [yes], [dnl
                   AC_SUBST([SAGE_WHEELS], [no])
                 ], [dnl
                   AC_SUBST([SAGE_WHEELS], [yes])
                 ])
              ])

# Check whether we are on a supported platform
AC_CANONICAL_BUILD()
AC_CANONICAL_HOST()

case $host in
dnl The following are all supported platforms.
*-*-freebsd*);;
*-*-linux*);;
*-*-darwin*);;

dnl Wildcard for unsupported platforms
*)
AC_MSG_ERROR([[
You are attempting to build Sage on $host,
which is not a supported platform for Sage]]);;
esac

dnl Issue #38039: Alert users on WSL early about a source tree
dnl that has not been cloned correctly.
dnl This will save users from running into build errors later.
AC_MSG_CHECKING([the symbolic links in the source tree])
AS_IF([test -L build/pkgs/liblzma/package-version.txt], [dnl OK
    AC_MSG_RESULT([intact])
], [dnl Either replaced by a copy (OK)
    dnl  or replaced by the name of the link target (BAD, misconfigured git clone in WSL)
    AS_IF([test ! -e build/pkgs/sagelib/src], [dnl
        AC_MSG_RESULT([intact (with links to embedded source trees pruned)])
    ], [dnl
        AS_IF([test -d build/pkgs/sagelib/src], [dnl
            AC_MSG_RESULT([broken (links to directories have been replaced by copies)])
        ], [dnl
            AC_MSG_RESULT([broken])
        ])
        AC_MSG_NOTICE([Sorry, the symbolic links in this source tree are broken.])
        AC_MSG_NOTICE([See README.md for installation instructions.])
        AC_MSG_ERROR([Exiting, as Sage cannot be built from this source tree.])
    ])
])

###############################################################################
# Check general programs
###############################################################################

AC_PROG_SED

AC_CHECK_PROG(found_ar, ar, yes, no)
if test x$found_ar != xyes
then
    AC_MSG_NOTICE([Sorry, the 'ar' command must be in the path to build AC_PACKAGE_NAME])
    AC_MSG_NOTICE([On some systems it can be found in /usr/ccs/bin ])
    AC_MSG_NOTICE(['ar' is also part of the GNU 'binutils' package.])
    AC_MSG_ERROR([Exiting, as the archiver 'ar' can not be found.])
fi

AC_CHECK_PROG(found_patch, patch, yes, no)
if test x$found_patch != xyes
then
    AC_MSG_NOTICE([Sorry, the 'patch' command must be in the path to build AC_PACKAGE_NAME])
    AC_MSG_NOTICE([See e.g. https://www.gnu.org/software/patch/])
    AC_MSG_ERROR([Exiting, as the utility 'patch' can not be found.])
fi

AC_CHECK_PROG(found_m4, m4, yes, no)
if test x$found_m4 != xyes
then
    AC_MSG_NOTICE([Sorry, the 'm4' command must be in the path to build AC_PACKAGE_NAME])
    AC_MSG_NOTICE([On some systems it can be found in /usr/ccs/bin])
    AC_MSG_NOTICE([See also http://www.gnu.org/software/m4/])
    AC_MSG_ERROR([Exiting, as the macro processor 'm4' can not be found.])
fi

m4_ifndef([PKG_PROG_PKG_CONFIG], [m4_errprint(
[Error: could not locate the pkg-config autoconf macros. These are
usually located in /usr/share/aclocal/pkg.m4. If your macros are
in a different location, try setting the environment variable
ACLOCAL="aclocal -I/other/macro/dir" before running ./bootstrap
])
dnl Exit autoconf with exit code 16 in this case. This will be
dnl caught by the bootstrap script.
m4_exit(16)])

PKG_PROG_PKG_CONFIG([0.29], [
    AC_MSG_NOTICE([Sorry, the 'pkg-config' command version 0.29 or better must be in the path to build AC_PACKAGE_NAME])
    AC_MSG_NOTICE([Please install 'pkg-config' (also known as 'pkgconf'), e.g. from http://pkgconf.org/.])
    AC_MSG_ERROR([Exiting, as 'pkg-config' cannot be found.])
])

AC_CHECK_PROG(found_ranlib, ranlib, yes, no)
if test x$found_ranlib != xyes
then
    AC_MSG_NOTICE([Sorry, the 'ranlib' command must be in the path to build AC_PACKAGE_NAME])
    AC_MSG_NOTICE([On some systems it can be found in /usr/ccs/bin ])
    AC_MSG_NOTICE(['ranlib' is also part of the GNU 'binutils' package.])
    AC_MSG_ERROR([Exiting, as 'ranlib' can not be found.])
fi

AC_CHECK_PROG(found_strip, strip, yes, no)
if test x$found_strip != xyes
then
    AC_MSG_NOTICE([Sorry, the 'strip' command must be in the path to build AC_PACKAGE_NAME])
    AC_MSG_NOTICE([On some systems 'strip' can be found in /usr/ccs/bin ])
    AC_MSG_NOTICE(['strip' is also part of the GNU 'binutils' package.])
    AC_MSG_ERROR([Exiting, as 'strip' can not be found.])
fi

# Check tar
AC_CACHE_CHECK([for GNU or BSD tar], [ac_cv_path_TAR], [
AC_PATH_PROGS_FEATURE_CHECK(TAR, [tar gtar], [[
ac_version_TAR=`$ac_path_TAR --version 2>&1`
if echo "$ac_version_TAR" | grep >/dev/null GNU; then
    ac_cv_path_TAR=$ac_path_TAR
    if test $ac_prog = tar; then
        ac_path_TAR_found=:
    fi
fi
if echo "$ac_version_TAR" | grep >/dev/null bsdtar; then
    ac_cv_path_TAR=$ac_path_TAR
    if test $ac_prog = tar; then
        ac_path_TAR_found=:
    fi
fi
]],
[AC_MSG_ERROR([could not find either a GNU or BSD version of tar])],
[$PATH:/usr/sfw/bin])
])

command_TAR=`command -v tar 2>/dev/null`
AS_IF([test x$command_TAR != x$ac_cv_path_TAR],
      [AC_MSG_ERROR([[found a good version of tar in $ac_cv_path_TAR, but it's not the first "tar" program in your PATH]])]
)

# Check make (unless MAKE is set)
if test -z "$MAKE"; then
    AC_CACHE_CHECK([for GNU make], [ac_cv_path_MAKE], [
    AC_PATH_PROGS_FEATURE_CHECK(MAKE, [make gmake], [[
    ac_version_MAKE=`$ac_path_MAKE --version 2>&1`
    if echo "$ac_version_MAKE" | grep >/dev/null GNU; then
        ac_cv_path_MAKE=$ac_path_MAKE
        if test $ac_prog = make; then
            ac_path_MAKE_found=:
        fi
    fi
    ]],
    [AC_MSG_ERROR([could not find a GNU version of make])],
    [$PATH:/usr/sfw/bin])
    ])

    command_MAKE=`command -v make 2>/dev/null`
    AS_IF([test x$command_MAKE != x$ac_cv_path_MAKE],
          [AC_MSG_ERROR([[found GNU make in $ac_cv_path_MAKE, but it's not the first "make" program in your PATH]])])
fi

m4_pushdef([SAGE_PREREQ_URL],[See https://doc.sagemath.org/html/en/reference/spkg/_prereq.html])
m4_pushdef([SAGE_BOOTSTRAP_URL],[See https://doc.sagemath.org/html/en/reference/spkg/_bootstrap.html])

# check for boost, hopefully supporting c++17
  AX_BOOST_BASE([1.66.0], [], [
    AC_MSG_ERROR([could not find boost library installation. $SAGE_PREREQ_URL])
  ])

# Check for bzip2 and libbz2 
   AC_CHECK_HEADER(bzlib.h, [
      AC_SEARCH_LIBS([BZ2_bzCompress], [bz2], [
        AC_PATH_PROG([bzip2_prog], [bzip2])
        AS_IF([test x$bzip2_prog = x],
              [AC_MSG_ERROR([could not find bzip2 executable. $SAGE_PREREQ_URL])])
      ], [AC_MSG_ERROR([could not find libbz2 library. $SAGE_PREREQ_URL])])
    ], [AC_MSG_ERROR([could not find bzlib.h - the header of libbz2 library. $SAGE_PREREQ_URL])
   ])

# choose BLAS/LAPACK on Darwin
SAGE_DARWIN_PKG_CONFIG_PATH=
case $host in
  *-*-darwin*)
   AC_ARG_WITH([darwin-accelerate],
            [AS_HELP_STRING([--with-darwin-accelerate={yes (default)},no}],
                            [use Darwin (macOS) Accelerate BLAS/LAPACK])],
            [SAGE_DARWIN_ACCELERATE="$withval"],
            [SAGE_DARWIN_ACCELERATE="yes"])
   AC_SUBST([SAGE_DARWIN_ACCELERATE])
   AS_IF([test x$SAGE_DARWIN_ACCELERATE = xyes],
    [SAGE_DARWIN_PKG_CONFIG_PATH=`pwd`"/build/platform/darwin/accelerate/pkgconfig:"])
    ;;
  *)
   SAGE_DARWIN_ACCELERATE="no"
   ;;
esac

# Check for zlib
    PKG_CHECK_MODULES([zlib], [zlib >= 1.2.11], [], [
      case $host in
         *-*-darwin*)
	 SAGE_DARWIN_PKG_CONFIG_PATH="$SAGE_DARWIN_PKG_CONFIG_PATH"`pwd`"/build/platform/darwin/zlib/pkgconfig:"
         ;;
         *)
         AC_MSG_ERROR([could not find pkg-config zlib.pc file. $SAGE_PREREQ_URL])
      esac
    ]) 
    AC_CHECK_LIB([z], [inflateEnd], [],
         [AC_MSG_ERROR([could not find libz. $SAGE_PREREQ_URL])])
    AC_CHECK_LIB([z], [inflateValidate], [],
       [AC_MSG_ERROR([libz does not have inflateValidate. $SAGE_PREREQ_URL])])
    AC_CHECK_HEADER([zlib.h], [],
       [AC_MSG_ERROR([cannot find libz headers. $SAGE_PREREQ_URL])])

# check for liblzma

PKG_CHECK_MODULES([liblzma], [liblzma], [], [
    AC_MSG_ERROR([liblzma should be provided. SAGE_BOOTSTRAP_URL])])

########################################################################
# Check for Python 3 for venv (required system package)
########################################################################

m4_pushdef([PYTHON_MIN_VERSION],               [3.13.0])
m4_pushdef([PYTHON_LT_VERSION],                [3.16.0])

AC_ARG_WITH([python],
            [AS_HELP_STRING([--with-python=PYTHON3],
                            [Python 3 executable to use for the Sage venv; default: python3])])
AS_IF([test x"$with_python" = x2], [AC_MSG_ERROR([Sage cannot be built on Python 2. Exiting.])])
AS_IF([test x"$with_python" = x3], [
    AC_MSG_NOTICE([The meaning of the option --with-python has changed in Sage 9.2. Ignoring.])
    with_python=''
])
AS_IF([test x"$with_python" = x"no"],
      [AC_MSG_ERROR([building Sage --without-python is not supported])])

ac_path_PYTHON3="$with_python"
check_modules="sqlite3, ctypes, math, hashlib, socket, ssl, ensurepip, zlib"

AC_CACHE_CHECK([for python3 >= ]PYTHON_MIN_VERSION[, < ]PYTHON_LT_VERSION[ with modules $check_modules], [ac_cv_path_PYTHON3], [
  AS_IF([test x"$ac_path_PYTHON3" != x], [dnl checking explicitly specified $with_python
     AC_MSG_RESULT([])
     AC_PATH_PROG([ac_path_PYTHON3], [$ac_path_PYTHON3])
     SAGE_CHECK_PYTHON_FOR_VENV([$ac_path_PYTHON3],
                                     PYTHON_MIN_VERSION, PYTHON_LT_VERSION,
                                     $check_modules, [
              dnl It is good
              ac_cv_path_PYTHON3="$ac_path_PYTHON3"
              ac_path_PYTHON3_found=:
              AC_MSG_RESULT([yes])
              dnl introduction for AC_MSG_RESULT printed by AC_CACHE_CHECK
              AC_MSG_CHECKING([for python3 >= ]PYTHON_MIN_VERSION[, < ]PYTHON_LT_VERSION[ with modules $check_modules])
     ])
     AS_IF([test -z "$ac_cv_path_PYTHON3"], [
         AC_MSG_ERROR([the python3 selected using --with-python=$with_python is not suitable])
     ])
  ], [dnl checking the default system python3
     AC_MSG_RESULT([])
     AC_PATH_PROGS_FEATURE_CHECK([PYTHON3], [python3], [
          SAGE_CHECK_PYTHON_FOR_VENV([$ac_path_PYTHON3],
                                     PYTHON_MIN_VERSION, PYTHON_LT_VERSION,
                                     $check_modules, [
              dnl It is good
              ac_cv_path_PYTHON3="$ac_path_PYTHON3"
              ac_path_PYTHON3_found=:
              AC_MSG_RESULT([yes])
              dnl introduction for AC_MSG_RESULT printed by AC_CACHE_CHECK
              AC_MSG_CHECKING([for python3 >= ]PYTHON_MIN_VERSION[, < ]PYTHON_LT_VERSION[ with modules $check_modules])
          ])
      ])
  ])
])

AS_IF([test -z "$ac_cv_path_PYTHON3"], [
    AC_MSG_NOTICE([No suitable system Python found.])
    AC_MSG_NOTICE([Please install Python >= ]PYTHON_MIN_VERSION[ and < ]PYTHON_LT_VERSION[ with the following modules: $check_modules])
    AC_MSG_NOTICE([You can also specify a Python executable using --with-python=/path/to/python3])
    AC_MSG_ERROR([A suitable system Python is required to build Sage.])
])

PYTHON_FOR_VENV="$ac_cv_path_PYTHON3"
AC_SUBST([PYTHON_FOR_VENV])

dnl Set PYTHON_VERSION based on the found system python
PYTHON_VERSION=$("$PYTHON_FOR_VENV" -c "import sysconfig; print(sysconfig.get_python_version())")
AC_SUBST([PYTHON_MINOR], [$(echo $PYTHON_VERSION | cut -d. -f2)])
export PYTHON_MINOR

dnl Handle SAGE_VENV configuration
AS_VAR_IF([SAGE_VENV], [auto], [SAGE_VENV=$SAGE_VENV_AUTO])
AS_CASE([$SAGE_VENV],
    [no],  [SAGE_VENV='${SAGE_LOCAL}'],dnl Quoted so that it is resolved at build time by shell/Makefile
    [yes], [SAGE_VENV='${SAGE_LOCAL}'/var/lib/sage/venv-python$PYTHON_VERSION]
)

dnl Clean up temporary directories created by the check
rm -rf conftest.dir conftest_venv

m4_popdef([PYTHON_MIN_VERSION])
m4_popdef([PYTHON_LT_VERSION])

# Check that perl is available, with version 5.8.0 or later.
# Some packages need perl, however it is not clear whether Sage really
# requires version >= 5.8.0.  The R package *used* to require it, but
# not anymore. -- Jeroen Demeyer
AC_PATH_PROG([PERL],[perl])
AX_PROG_PERL_VERSION([5.8.0],[],[
    AC_MSG_ERROR([Exiting, since AC_PACKAGE_NAME requires perl-5.8.0 or later])
])

###############################################################################
# Check C/C++/Fortran compilers
###############################################################################

# Save compiler flags as configured by the user.
# We have to redo this, because otherwise `AC_PROG_CC` will just overwrite them.
AC_SUBST(CFLAGS, "$CFLAGS")
AC_SUBST(CXXFLAGS, "$CXXFLAGS")
AC_SUBST(FCFLAGS, "$FCFLAGS")
AC_SUBST(F77FLAGS, "$F77FLAGS")
AC_ARG_VAR(CFLAGS, C compiler flags)
AC_ARG_VAR(CXXFLAGS, C compiler flags)
AC_ARG_VAR(FCFLAGS, Fortran compiler flags)
AC_ARG_VAR(F77CFLAGS, Fortran 77 compiler flags)

SAGE_CHECK_CONDA_COMPILERS

AC_PROG_CC()
AC_PROG_CPP()
AC_PROG_CXX()
AC_PROG_FC()

AC_SUBST(CC)
AC_SUBST(FC)

# On darwin, also set the objective C/C++ compilers
# Checking on all platforms doesn't hurt and stops
# configure from sending an error when run on non-darwin.
AC_PROG_OBJC()
AC_PROG_OBJCXX()
AC_SUBST(OBJC)
AC_SUBST(OBJCXX)

AS_IF([test "x$CXX" = x], [AC_MSG_ERROR([a C++ compiler is missing. $SAGE_PREREQ_URL])])

# Require suitable system compilers; Sage does not build its own toolchain.
AC_LANG_PUSH([C])
AX_COMPILER_VENDOR()
AS_IF([test "x$ax_cv_c_compiler_vendor" = xgnu], [
    AS_CASE([$host], [*-apple-darwin*], [
        AC_MSG_ERROR([Cannot build Sage on macOS with GNU GCC. Use Apple's Clang compilers. SAGE_PREREQ_URL])
    ])
])
AS_IF([test "x$ac_cv_prog_cc_c99" = xno || test "x$ac_cv_prog_cc_stdc" = xno], [
    AC_MSG_ERROR([your C compiler cannot compile C99 code. SAGE_PREREQ_URL])
])
AC_LANG_POP([C])

# Retain the compiler command without the C++ standard flag for packages
# that select their own standard.
AC_SUBST([SAGE_CXX_WITHOUT_STD], [$CXX])
AX_CXX_COMPILE_STDCXX_11([], [mandatory])
AC_SUBST([CXX])

# GCC and G++ must be supported versions and agree with each other.
# Clang also defines __GNUC__, so use AX_COMPILER_VENDOR to distinguish it.
AS_IF([test "x$ax_cv_c_compiler_vendor" = xgnu], [
    AC_MSG_CHECKING([the versions of $CC and $CXX])
    GCC_VERSION=`$CC -dumpfullversion -dumpversion 2>/dev/null || $CC -dumpversion`
    GXX_VERSION=`$CXX -dumpfullversion -dumpversion 2>/dev/null || $CXX -dumpversion`
    AC_MSG_RESULT([$GCC_VERSION and $GXX_VERSION])
    AS_VERSION_COMPARE([$GCC_VERSION], [10.3], [
        AC_MSG_ERROR([$CC version $GCC_VERSION is too old; GCC >= 10.3 is required. SAGE_PREREQ_URL])
    ])
    AS_VERSION_COMPARE([$GCC_VERSION], [17], [], [
        AC_MSG_ERROR([$CC version $GCC_VERSION is too recent for this version of Sage. SAGE_PREREQ_URL])
    ], [
        AC_MSG_ERROR([$CC version $GCC_VERSION is too recent for this version of Sage. SAGE_PREREQ_URL])
    ])
    AS_IF([test "$GCC_VERSION" != "$GXX_VERSION"], [
        AC_MSG_ERROR([$CC ($GCC_VERSION) and $CXX ($GXX_VERSION) are not the same version. SAGE_PREREQ_URL])
    ])
])

# Check that the assembler and linker selected by CXX match explicit AS/LD.
for sage_tool in AS LD; do
    AS_VAR_COPY([sage_tool_command], [$sage_tool])
    AS_IF([test -n "$sage_tool_command"], [
        AS_CASE([$sage_tool], [AS], [sage_tool_name=as], [LD], [sage_tool_name=ld])
        sage_cxx_tool=`$CXX -print-prog-name=$sage_tool_name 2>/dev/null`
        sage_cxx_tool=`command -v $sage_cxx_tool 2>/dev/null`
        sage_configured_tool=`command -v $sage_tool_command`
        AS_IF([test -n "$sage_cxx_tool" && ! test "$sage_cxx_tool" -ef "$sage_configured_tool"], [
            AC_MSG_ERROR([unset $sage_tool or set it to match your compiler's $sage_tool_name])
        ])
    ])
done

# Free-form Fortran is required, but each package chooses its own FCFLAGS.
AS_IF([test -z "$FC"], [
    AC_MSG_ERROR([a Fortran compiler is missing. SAGE_PREREQ_URL])
])
sage_saved_fcflags="$FCFLAGS"
AC_FC_FREEFORM([], [
    AC_MSG_ERROR([your Fortran compiler does not accept free-form source code. SAGE_PREREQ_URL])
])
FCFLAGS="$sage_saved_fcflags"
AS_CASE([$FC], [*gfortran*], [
    AC_MSG_CHECKING([the version of $FC])
    GFORTRAN_VERSION=`$FC -dumpfullversion -dumpversion 2>/dev/null || $FC -dumpversion`
    AC_MSG_RESULT([$GFORTRAN_VERSION])
    AS_VERSION_COMPARE([$GFORTRAN_VERSION], [10.3], [
        AC_MSG_ERROR([$FC version $GFORTRAN_VERSION is too old; gfortran >= 10.3 is required. SAGE_PREREQ_URL])
    ])
    AS_VERSION_COMPARE([$GFORTRAN_VERSION], [17], [], [
        AC_MSG_ERROR([$FC version $GFORTRAN_VERSION is too recent for this version of Sage. SAGE_PREREQ_URL])
    ], [
        AC_MSG_ERROR([$FC version $GFORTRAN_VERSION is too recent for this version of Sage. SAGE_PREREQ_URL])
    ])
])

CFLAGS_MARCH=""
AS_IF([test "x$sage_use_march_native" != xno && test "x$SAGE_FAT_BINARY" != xyes], [
    AX_CHECK_COMPILE_FLAG([-march=native], [CFLAGS_MARCH="-march=native"])
])
AC_SUBST([CFLAGS_MARCH])

AC_LANG_PUSH([C])
AX_OPENMP([AC_SUBST([OPENMP_CFLAGS])
           AC_SUBST([OPENMP_CLIB])])
AC_LANG_POP([C])
AC_LANG_PUSH([C++])
AX_OPENMP([AC_SUBST([OPENMP_CXXFLAGS])
           AC_SUBST([OPENMP_CXXLIB])])
AC_LANG_POP([C++])


###############################################################################
# Check header files
###############################################################################


# complex.h is one that might not exist on older systems.
AC_LANG(C++)
AC_CHECK_HEADER([complex.h],[],[
    AC_MSG_ERROR([Exiting, since you do not have the 'complex.h' header file.])
])


###############################################################################
# Check libraries
###############################################################################

# First check for something that should be in any maths library (sqrt).
AC_LANG(C++)
AC_CHECK_LIB(m,sqrt,[],[
                       AC_MSG_ERROR([Exiting, since a maths library was not found.])
                       ])

###############################################################################
# System terminal libraries (readline/history and ncurses/terminfo)
###############################################################################

sage_terminal_save_CPPFLAGS="$CPPFLAGS"
sage_terminal_save_LIBS="$LIBS"
AC_LANG_PUSH([C])

# Prefer pkg-config, including wide ncurses on systems providing only that ABI.
PKG_CHECK_MODULES([NCURSES], [ncurses >= 6.0], [], [
    PKG_CHECK_MODULES([NCURSESW], [ncursesw >= 6.0], [
        NCURSES_CFLAGS="$NCURSESW_CFLAGS"
        NCURSES_LIBS="$NCURSESW_LIBS"
    ], [
        AC_SEARCH_LIBS([wresize], [ncurses ncursesw curses], [
            AS_IF([test "$ac_cv_search_wresize" != "none required"], [
                NCURSES_LIBS="$ac_cv_search_wresize"
            ])
        ], [AC_MSG_ERROR([could not find a suitable ncurses library. SAGE_PREREQ_URL])])
    ])
])
CPPFLAGS="$sage_terminal_save_CPPFLAGS $NCURSES_CFLAGS"
LIBS="$NCURSES_LIBS $sage_terminal_save_LIBS"
AC_CHECK_HEADER([ncurses.h], [], [
    AC_MSG_ERROR([could not find ncurses.h. SAGE_PREREQ_URL])
])
AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <ncurses.h>]], [[wresize(0, 0, 0);]])], [], [
    AC_MSG_ERROR([could not link against ncurses with wresize support. SAGE_PREREQ_URL])
])

PKG_CHECK_MODULES([READLINE], [readline >= 6.0], [
    PKG_CHECK_VAR([SAGE_READLINE_PREFIX], [readline], [prefix])
], [
    AC_SEARCH_LIBS([rl_bind_keyseq], [readline], [
        AS_IF([test "$ac_cv_search_rl_bind_keyseq" != "none required"], [
            READLINE_LIBS="$ac_cv_search_rl_bind_keyseq"
        ])
    ], [AC_MSG_ERROR([could not find GNU readline with rl_bind_keyseq support. SAGE_PREREQ_URL])])
])
# Include the terminal backend for static readline installations too.
READLINE_LIBS="$READLINE_LIBS $NCURSES_LIBS"
CPPFLAGS="$sage_terminal_save_CPPFLAGS $READLINE_CFLAGS $NCURSES_CFLAGS"
LIBS="$READLINE_LIBS $sage_terminal_save_LIBS"
AC_CHECK_HEADER([readline/readline.h], [], [
    AC_MSG_ERROR([could not find readline/readline.h. SAGE_PREREQ_URL])
])
# Apple's libedit compatibility library is insufficient: require this GNU API.
AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <stdio.h>
#include <readline/readline.h>]], [[rl_bind_keyseq("", 0);]])], [], [
    AC_MSG_ERROR([could not link against GNU readline with rl_bind_keyseq support. SAGE_PREREQ_URL])
])

AC_SUBST([NCURSES_CFLAGS])
AC_SUBST([NCURSES_LIBS])
AC_SUBST([READLINE_CFLAGS])
AC_SUBST([READLINE_LIBS])
AC_SUBST([SAGE_READLINE_PREFIX])
CPPFLAGS="$sage_terminal_save_CPPFLAGS"
LIBS="$sage_terminal_save_LIBS"
AC_LANG_POP([C])

# Check that we are not building in a directory containing spaces
AS_IF([echo "$ac_pwd" |grep " " >/dev/null],
      AC_MSG_ERROR([the path to the Sage root directory ($ac_pwd) contains a space. Sage will not build correctly in this case])
)

###############################################################################
# Collect substitutions for build/make/Makefile.in
###############################################################################

# $(TOOLCHAIN) variable containing prerequisites for the build
SAGE_TOOLCHAIN=""
if test "$SAGE_INSTALL_CCACHE" = yes ; then
    SAGE_TOOLCHAIN="$SAGE_TOOLCHAIN ccache"
fi
AC_SUBST([SAGE_TOOLCHAIN])

AC_ARG_ENABLE([experimental-packages],
  [AS_HELP_STRING([--enable-experimental-packages],
    [allow installing experimental packages (default: no = ask for user confirmation for each package)])])
AC_ARG_ENABLE([download-from-upstream-url],
  [AS_HELP_STRING([--disable-download-from-upstream-url],
    [disallow downloading packages from their upstream URL if they cannot be found on the Sage mirrors])], [],
    [AS_VAR_SET([enable_download_from_upstream_url], [yes])])

AC_ARG_ENABLE(
  [system-site-packages], [AS_HELP_STRING(
    [--enable-system-site-packages],
    [allow the use of python packages from the system (experimental; default: no)]
  )], [
  AS_IF([test "x$enable_system_site_packages" = "xyes"], [
    dnl When installing python SPKGs in the presence of system-site
    dnl packages, we need to --ignore-installed so that a patched SPKG
    dnl can be installed in the presence of an unpatched system package
    dnl that appears (to pip) to be identical. The --no-deps flag is
    dnl then needed because --ignore-installed will make any installed
    dnl dependencies invisible to pip, who does not appreciate that.
    SAGE_PIP_INSTALL_FLAGS="${SAGE_PIP_INSTALL_FLAGS} --no-deps --ignore-installed"

    SAGE_VENV_FLAGS="${SAGE_VENV_FLAGS} --system-site-packages"

    dnl We want to raise an error if the user asked for "system site
    dnl packages" but the system python will not be used. Technically
    dnl that causes no problems (SAGE_PYTHON_PACKAGE_CHECK always fails,
    dnl so SPKGs are used for all python packages), but it may be confusing
    dnl to end users who expect the flag to actually give them access to
    dnl their system python packages and who may not be paying close
    dnl attention to their ./configure output.
    with_system_python3="force"

    dnl This is substituted in to build/bin/sage-build-env-config.in for use
    dnl by build/bin/sage-get-system-packages
    ENABLE_SYSTEM_SITE_PACKAGES=yes
  ])
])
AC_SUBST([ENABLE_SYSTEM_SITE_PACKAGES])
AC_SUBST([SAGE_PIP_INSTALL_FLAGS])
AC_SUBST([SAGE_VENV_FLAGS])

SAGE_SPKG_OPTIONS=""
AS_IF([test "x$enable_experimental_packages" = "xyes"], [
  AS_VAR_APPEND([SAGE_SPKG_OPTIONS], [" -y"])
])
AS_IF([test "x$enable_download_from_upstream_url" = "xyes"], [
  AS_VAR_APPEND([SAGE_SPKG_OPTIONS], [" -o"])
])
AC_SUBST([SAGE_SPKG_OPTIONS])

AC_ARG_ENABLE([cvxopt],
  AS_HELP_STRING([--disable-cvxopt],
                 [disable build of the cvxopt package and its prerequisite suitesparse]), [
    for pkg in cvxopt suitesparse; do
      AS_VAR_SET([SAGE_ENABLE_$pkg], [$enableval])
    done
  ])

AC_ARG_ENABLE([notebook],
  AS_HELP_STRING([--disable-notebook],
                 [disable build of the Jupyter notebook and related packages]), [
    for pkg in notebook nbconvert beautifulsoup4 nbformat nbclient terminado send2trash prometheus_client mistune pandocfilters bleach defusedxml jsonschema jupyter_jsmol argon2_cffi argon2_cffi_bindings webencodings tinycss2 ipympl soupsieve fastjsonschema anyio arrow async_lru fqdn isoduration json5 jsonpointer jsonschema_specifications jupyter_events jupyter_lsp jupyter_server jupyter_server_terminals jupyterlab jupyterlab_server jupyterlab_pygments jupyterlab_mathjax2 jupyter_sphinx notebook_shim overrides python_json_logger pyyaml referencing rfc3339_validator rfc3986_validator sniffio types_python_dateutil uri_template webcolors websocket_client httpx httpcore h11 rpds_py; do
      AS_VAR_SET([SAGE_ENABLE_$pkg], [$enableval])
    done
  ])

AC_ARG_ENABLE([r],
  AS_HELP_STRING([--disable-r],
                 [disable build of the R package and related packages]), [
    for pkg in r rpy2 r_jupyter tzlocal pytz_deprecation_shim tzdata; do
      AS_VAR_SET([SAGE_ENABLE_$pkg], [$enableval])
    done
  ])

AC_ARG_ENABLE([sagetex],
  AS_HELP_STRING([--disable-sagetex],
                 [don't build SageTeX]), [
    AS_VAR_SET([SAGE_ENABLE_sagetex], [$enableval])
  ])

AC_ARG_ENABLE([doc],
  AS_HELP_STRING([--disable-doc],
                 [disable build of the Sage documentation and packages depending on it]), [
    dnl Disable packages needed for docbuilding
    for pkg in sage_docbuild alabaster babel snowballstemmer imagesize sphinx sphinxcontrib_devhelp sphinxcontrib_jsmath sphinxcontrib_serializinghtml sphinxcontrib_applehelp sphinxcontrib_htmlhelp sphinxcontrib_qthelp sphinxcontrib_websupport jupyter_sphinx furo sphinx_copybutton sphinx_inline_tabs mathjax sphinx_basic_ng; do
      AS_VAR_SET([SAGE_ENABLE_$pkg], [$enableval])
    done
    AS_VAR_IF([enableval], [no], [dnl Disable the docbuild by disabling the install tree for documentation
        AS_VAR_SET([SAGE_DOCS], [])dnl
    ])
  ])

AC_ARG_ENABLE([sagelib],
  AS_HELP_STRING([--disable-sagelib],
                 [disable build of the Sage library and packages depending on it]), [
    for pkg in sagelib sage_docbuild sage_setup; do
      AS_VAR_SET([SAGE_ENABLE_$pkg], [$enableval])
    done
  ])


dnl Handle combinations of --disable-foo flags that may enable us to
dnl prune even more dependencies.
AS_IF([test "$SAGE_ENABLE_notebook" = no -a "$SAGE_ENABLE_sagelib" = no], [
    for pkg in jupyter_client ipykernel ipython zeromq pyzmq exceptiongroup; do
      AS_VAR_SET([SAGE_ENABLE_$pkg], [$enableval])
    done
  ])
AS_IF([test "$SAGE_ENABLE_r" = no -a "$SAGE_ENABLE_sage_docbuild" = no], [
  dnl pytz is needed only by rpy2 and babel, and babel is already
  dnl disabled by --disable-doc.
  for pkg in pytz; do
    AS_VAR_SET([SAGE_ENABLE_$pkg], [$enableval])
  done
])
AS_IF([test "$SAGE_ENABLE_r" = no -a "$SAGE_ENABLE_notebook" = no], [
  dnl These two are dependencies of both rpy2 and some notebook stuff
  for pkg in cffi pycparser; do
    AS_VAR_SET([SAGE_ENABLE_$pkg], [$enableval])
  done
])

SAGE_SPKG_COLLECT()
SAGE_CHECK_SYSTEM_LIBTOOL()

AC_SUBST(SAGE_PKG_CONFIG_PATH, [$SAGE_DARWIN_PKG_CONFIG_PATH'$SAGE_LOCAL/lib/pkgconfig'])

AC_CONFIG_FILES([build/make/Makefile-auto build/make/Makefile])
AC_CONFIG_FILES([src/bin/sage-env-config src/bin/sage-src-env-config build/bin/sage-build-env-config])
AC_CONFIG_FILES([build/platform/meson/sage-configure-native-file.ini])

dnl Create basic directories needed for Sage
AC_CONFIG_COMMANDS(mkdirs,
    [
        for d in "$SAGE_LOGS" "$SAGE_LOCAL" \
            "$SAGE_LOCAL/bin" "$SAGE_LOCAL/etc" \
            "$SAGE_LOCAL/include" "$SAGE_LOCAL/lib" \
            "$SAGE_LOCAL/lib/pkgconfig" \
            "$SAGE_SHARE" "$SAGE_LOCAL/var/lib/sage/installed"; do
                AC_MSG_NOTICE([creating directory $d])
                mkdir -p "$d" || AC_MSG_ERROR(could not create $d)
        done

        if test -d "$SAGE_LOCAL/lib64"; then
            if test ! -L "$SAGE_LOCAL/lib64"; then
                AC_MSG_NOTICE([[$SAGE_LOCAL/lib64 is not a symlink, see Issue #19782]])
                AC_MSG_ERROR([[Cannot perform incremental update, run "make distclean && make"]])
            fi
        else
            AC_MSG_NOTICE([[creating symbolic link lib64 -> lib]])
            ln -s lib "$SAGE_LOCAL/lib64"
        fi
        dnl Check that the file system is sufficiently functional
        if test -z "$SAGE_BUILD_DIR"; then
            SAGE_BUILD_DIR="$SAGE_LOCAL/var/tmp/sage/build"
        fi
        AC_MSG_NOTICE([creating directory $SAGE_BUILD_DIR])
        mkdir -p "$SAGE_BUILD_DIR" || AC_MSG_ERROR([error creating directory $SAGE_BUILD_DIR (SAGE_BUILD_DIR)])
        rm -f "$SAGE_BUILD_DIR"/conftest
        touch "$SAGE_BUILD_DIR"/conftest || AC_MSG_ERROR([error creating a file in $SAGE_BUILD_DIR])
        chmod +x "$SAGE_BUILD_DIR"/conftest || AC_MSG_ERROR([error setting file permissions +x in $SAGE_BUILD_DIR])
        test -x "$SAGE_BUILD_DIR"/conftest || AC_MSG_ERROR([file permissions +x did not persist in $SAGE_BUILD_DIR])
        chmod -x "$SAGE_BUILD_DIR"/conftest || AC_MSG_ERROR([error setting file permissions -x in $SAGE_BUILD_DIR])
        test -x "$SAGE_BUILD_DIR"/conftest && AC_MSG_ERROR([file permissions -x did not persist in $SAGE_BUILD_DIR])
        rm -f "$SAGE_BUILD_DIR"/conftest
    ],
    [
        SAGE_LOGS="$SAGE_ROOT/logs/pkgs"
        SAGE_LOCAL="$SAGE_LOCAL"
        SAGE_SHARE="$SAGE_LOCAL/share"
    ])

AC_CONFIG_COMMANDS(links, [
    dnl Create links for the convenience of users
    SYMLINK="${ac_top_build_prefix}prefix"
    AS_IF([test -L "$SYMLINK" -o ! -e "$SYMLINK"], [
        AC_MSG_NOTICE([creating convenience symlink $SYMLINK -> $SAGE_LOCAL])
        rm -f "$SYMLINK"
        ln -sf "$SAGE_LOCAL" "$SYMLINK"
    ], [
        AC_MSG_NOTICE([cannot create convenience symlink $SYMLINK -> $SAGE_LOCAL because the file exists and is not a symlink; this is harmless])
    ])
    SYMLINK="${ac_top_build_prefix}venv"
    AS_IF([test -L "$SYMLINK" -o ! -e "$SYMLINK"], [
        AC_MSG_NOTICE([creating convenience symlink $SYMLINK -> $SAGE_VENV])
        rm -f "$SYMLINK"
        ln -sf "$SAGE_VENV" "$SYMLINK"
    ], [
        AC_MSG_NOTICE([cannot create convenience symlink $SYMLINK -> $SAGE_VENV because the file exists and is not a symlink; this is harmless])
    ])
], [
    SAGE_LOCAL="$SAGE_LOCAL"
    eval SAGE_VENV="$SAGE_VENV"dnl eval so as to evaluate the embedded ${SAGE_LOCAL}
])

AC_OUTPUT()

SAGE_SYSTEM_PACKAGE_NOTICE()

dnl vim:syntax=m4
