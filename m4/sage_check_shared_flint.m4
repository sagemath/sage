# Check that the libraries in LIBS use the same shared FLINT as Sage.
# $1 selects the consumers that must be loaded. $2 to $4 handle success,
# failure and configurations where the probe cannot be run, respectively.
AC_DEFUN([SAGE_CHECK_SHARED_FLINT], [
  sage_flint_save_CPPFLAGS="$CPPFLAGS"
  sage_flint_save_CFLAGS="$CFLAGS"
  sage_flint_save_LIBS="$LIBS"
  CPPFLAGS="$CPPFLAGS $1"
  CFLAGS="$CFLAGS -fPIC"
  LIBS="-lflint $LIBS"
  AS_CASE([$host_os],
    [linux*], [LIBS="-Wl,--no-as-needed $LIBS -ldl"],
    [freebsd*], [LIBS="-Wl,--no-as-needed $LIBS"])
  AS_CASE([$host_os], [linux*|freebsd*|darwin*], [
    AC_LANG_PUSH([C])
    AC_RUN_IFELSE([AC_LANG_SOURCE([[
      #include "$srcdir/src/sage/libs/eclib/check_flint.c"
    ]])], [$2], [$3], [$4])
    AC_LANG_POP([C])
  ], [$4])
  CPPFLAGS="$sage_flint_save_CPPFLAGS"
  CFLAGS="$sage_flint_save_CFLAGS"
  LIBS="$sage_flint_save_LIBS"
])
