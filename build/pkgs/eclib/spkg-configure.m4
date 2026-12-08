SAGE_SPKG_CONFIGURE([eclib], [
  SAGE_SPKG_DEPCHECK([ntl pari flint], [
    eclib_version=20250627
    PKG_CHECK_MODULES([ECLIB_NEW], [eclib >= 20261021], [
      AC_MSG_CHECKING([whether system FLINT supports this eclib])
      sage_eclib_save_LIBS="$LIBS"
      LIBS="-lflint $LIBS"
      AC_LINK_IFELSE([AC_LANG_PROGRAM([[
        #include <flint/fmpz_mat.h>
      ]], [[
        fmpz_mat_snf_transform(0, 0, 0, 0);
      ]])], [
        eclib_version=20261021
        AC_MSG_RESULT([yes])
      ], [AC_MSG_RESULT([no; using legacy eclib])])
      LIBS="$sage_eclib_save_LIBS"
      AS_CASE([$host_os], [linux*], [
        AS_IF([test "$eclib_version" = 20261021], [
          dnl A configured bundle of Singular uses the selected FLINT. Also
          dnl verify a system Singular if it is present.
          sage_eclib_singular_libs=
          PKG_CHECK_EXISTS([Singular], [
            sage_eclib_singular_libs=`$PKG_CONFIG --libs Singular`
          ])
          AC_MSG_CHECKING([whether eclib and Singular share the system FLINT])
          LIBS="-Wl,--no-as-needed -lflint $ECLIB_NEW_LIBS $sage_eclib_singular_libs $LIBS"
          AC_RUN_IFELSE([AC_LANG_SOURCE([[
            #include "$srcdir/src/sage/libs/eclib/check_flint.c"
          ]])], [AC_MSG_RESULT([yes])], [
            eclib_version=20250627
            AC_MSG_RESULT([no; using legacy eclib])
          ], [
            eclib_version=20250627
            AC_MSG_RESULT([cannot check when cross-compiling; using legacy eclib])
          ])
          LIBS="$sage_eclib_save_LIBS"
        ])
      ])
    ], [:])
    AS_IF([test "$eclib_version" = 20261021], [
      eclib_requirement=">= 20261021"
    ], [
      eclib_requirement="= 20250627"
    ])
    PKG_CHECK_MODULES([ECLIB], [eclib $eclib_requirement], [
      AC_CACHE_CHECK([for mwrank version >= 20250627], [ac_cv_path_MWRANK], [
        AC_PATH_PROGS_FEATURE_CHECK([MWRANK], [mwrank], [
            mwrank_version=`$ac_path_MWRANK -V 2>&1`
            AX_COMPARE_VERSION([$mwrank_version], [ge], [20250627], [
                ac_cv_path_MWRANK="$ac_path_MWRANK"
            ])
        ])
      ])
      AS_IF([test -z "$ac_cv_path_MWRANK"], [sage_spkg_install_eclib=yes])
    ], [
      sage_spkg_install_eclib=yes])
  ])
])
