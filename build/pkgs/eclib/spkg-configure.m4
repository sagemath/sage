SAGE_SPKG_CONFIGURE([eclib], [
  AC_REQUIRE([SAGE_SPKG_CONFIGURE_SINGULAR])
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
      ], [AC_MSG_RESULT([no; using the Sage eclib package])])
      LIBS="$sage_eclib_save_LIBS"
    ], [:])
    AS_IF([test "$eclib_version" = 20261021], [
      eclib_requirement=">= 20261021"
    ], [
      eclib_requirement="= 20250627"
    ])
    PKG_CHECK_MODULES([ECLIB], [eclib $eclib_requirement], [
      AC_MSG_CHECKING([whether system eclib uses the selected FLINT])
      sage_eclib_save_LIBS="$LIBS"
      LIBS="$ECLIB_LIBS $LIBS"
      sage_eclib_check_flags="-DSAGE_CHECK_SYSTEM_ECLIB"
      AS_IF([test -n "$SINGULAR_LIBS" && test "$sage_spkg_install_singular" = no], [
        LIBS="$SINGULAR_LIBS $LIBS"
        sage_eclib_check_flags="$sage_eclib_check_flags -DSAGE_CHECK_SYSTEM_SINGULAR"
      ])
      SAGE_CHECK_SHARED_FLINT([$sage_eclib_check_flags], [AC_MSG_RESULT([yes])], [
        AC_MSG_RESULT([no; using the Sage eclib package])
        sage_spkg_install_eclib=yes
      ], [
        AC_MSG_RESULT([cannot verify on this platform; using the Sage eclib package])
        sage_spkg_install_eclib=yes
      ])
      LIBS="$sage_eclib_save_LIBS"
      AS_IF([test x$sage_spkg_install_eclib = xno], [
        AC_CACHE_CHECK([for mwrank version >= 20250627], [ac_cv_path_MWRANK], [
          AC_PATH_PROGS_FEATURE_CHECK([MWRANK], [mwrank], [
              mwrank_version=`$ac_path_MWRANK -V 2>&1`
              AX_COMPARE_VERSION([$mwrank_version], [ge], [20250627], [
                  ac_cv_path_MWRANK="$ac_path_MWRANK"
              ])
          ])
        ])
        AS_IF([test -z "$ac_cv_path_MWRANK"], [sage_spkg_install_eclib=yes])
      ])
    ], [
      sage_spkg_install_eclib=yes])
  ])
])
