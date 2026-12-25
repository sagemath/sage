sirocco = dependency('libsirocco', required: false, disabler: true)
if not sirocco.found()
  # fallback for older versions without pkg-config
  sirocco = cc.find_library(
    'sirocco',
    required: get_option('sirocco'),
    disabler: true,
  )
endif
# Select the ECL dependency, executable, and configuration script together.
# Maxima must use the same ECL provider as sage.libs.ecl; loading two ECL
# versions into one process corrupts ECL's global state.
use_system_ecl = false
if is_windows
  ecl = disabler()
  conf_data.set('SAGE_ECL_CONFIG', '')
else
  system_ecl_bin = find_program(
    'ecl',
    version: '>=26.5.5',
    required: false,
  )
  if system_ecl_bin.found()
    # Do not combine an ecl executable with an unrelated ecl-config from
    # another prefix.
    system_ecl_config = find_program(
      fs.parent(system_ecl_bin.full_path()) / 'ecl-config',
      required: false,
    )
    use_system_ecl = system_ecl_config.found()
  endif

  if use_system_ecl
    ecl_version = run_command(
      system_ecl_bin,
      '--norc',
      '--eval',
      '(princ (lisp-implementation-version))',
      '--eval',
      '(quit)',
      check: true,
    ).stdout().strip()
    ecl_cflags = run_command(system_ecl_config, '--cflags', check: true)
    ecl_libs = run_command(system_ecl_config, '--libs', check: true)
    ecl = declare_dependency(
      version: ecl_version,
      compile_args: ecl_cflags.stdout().strip().split(),
      link_args: ecl_libs.stdout().strip().split(),
      variables: {
        'ecl_bin': system_ecl_bin.full_path(),
        'ecl_config': system_ecl_config.full_path(),
        'ecl_version': ecl_version,
      },
    )
    meson.override_dependency('ecl', ecl)
  else
    ecl_proj = subproject('ecl')
    ecl = ecl_proj.get_variable('ecl_dep')
  endif

  conf_data.set(
    'SAGE_ECL_CONFIG',
    ecl.get_variable(internal: 'ecl_config'),
  )
endif

if use_system_ecl
  maxima_check = run_command(
    system_ecl_bin,
    '--eval',
    '(require \'maxima)',
    '--eval',
    '(quit)',
    check: false,
  )
  if maxima_check.returncode() == 0
    # ecl does not have any problems with Maxima, so nothing needs to be set here:
    conf_data.set('SAGE_MAXIMA_FAS', '')
  else
    # Try Sage's custom maxima location
    sage_maxima = join_paths(
      get_option('SAGE_LOCAL'),
      'lib',
      'ecl-' + ecl_version,
      'maxima.fas',
    )
    maxima_check = run_command(
      system_ecl_bin,
      '--eval',
      '(require \'maxima "' + sage_maxima + '")',
      '--eval',
      '(quit)',
      check: false,
    )
    conf_data.set('SAGE_MAXIMA_FAS', sage_maxima)
  endif

  maxima_bin = find_program('maxima', required: false, disabler: true)
  maxima_present = maxima_check.returncode() == 0 and maxima_bin.found()
else
  maxima_present = false
endif
if not maxima_present
  if is_windows
    # We currently cannot build Maxima on Windows, so we disable it
    maxima = disabler()
  else
    # ECL does not have Maxima support
    maxima_proj = subproject('maxima')
    maxima = maxima_proj.get_variable('maxima_dep')
    # Use the freshly built maxima
    conf_data.set('SAGE_MAXIMA_FAS', maxima.get_variable(internal: 'MAXIMA_FAS'))
    conf_data.set(
      'SAGE_MAXIMA_PREFIX',
      maxima.get_variable(internal: 'MAXIMA_PREFIX'),
    )
    conf_data.set('SAGE_MAXIMA', maxima.get_variable(internal: 'MAXIMA_BIN'))
  endif
else
  maxima = declare_dependency()
  # ecl does not have any problems with Maxima, so nothing needs to be set here:
  conf_data.set('SAGE_MAXIMA_PREFIX', '')
  conf_data.set('SAGE_MAXIMA', maxima_bin.full_path())
endif

braiding = dependency(
  'libbraiding',
  version: '>=1.3.1',
  required: get_option('libbraiding'),
  disabler: true,
)

# HiGHS optimization solver (used by sage.numerical.backends.highs_backend)
# The HiGHS C API headers use relative includes like
# "lp_data/HighsCallbackStruct.h", so the "highs" subdirectory must be on the
# include path. This should come from highs.pc's Cflags automatically. Some
# Debian/Ubuntu packages have a broken includedir such as /usr/usr/include/highs,
# so fall back to reconstructing it from the correct pkg-config prefix.
highs_dep = dependency(
  'highs',
  version: '>=1.12.0',
  method: 'pkg-config',
  required: false,
)
if highs_dep.found()
  highs_header = 'interfaces/highs_c_api.h'
  if cc.has_header(highs_header, dependencies: highs_dep)
    highs = highs_dep
  else
    highs_prefix = highs_dep.get_variable(pkgconfig: 'prefix', default_value: '')
    highs_includedir = highs_prefix / 'include' / 'highs'
    highs = declare_dependency(
      dependencies: [highs_dep],
      compile_args: ['-I' + highs_includedir],
    )
    cc.has_header(highs_header, dependencies: highs, required: true)
  endif
else
  highs_proj = subproject(
    'highs',
    default_options: [
      'do_install=false',
      'highsint64=false',
      'with_pybind11=false',
      'with_tests=false',
    ],
  )
  highs = highs_proj.get_variable('highs_dep')
endif
gc = dependency(
  ['bdw-gc-threaded', 'bdw-gc'],
  version: '>=7.6.4',
  required: not is_windows,
  disabler: true,
)


# This can go back to a simple
#
# dependency('libhomfly', required: get_option('libhomfly'), disabler: true)
#
# when the fallback is removed.
homfly = dependency(
  'libhomfly',
  required: get_option('libhomfly').disabled() ? get_option('libhomfly') : false,
  disabler: true,
)
if not homfly.found() and not get_option('libhomfly').disabled()
  # fallback for older versions without pkg-config
  homfly = cc.find_library(
    'homfly',
    has_headers: ['homfly.h'],
    required: get_option('libhomfly'),
    disabler: true,
  )
endif

py.install_sources(
  '__init__.py',
  'all.py',
  'braiding.pyx',
  'ecl.pxd',
  'ecl.pyx',
  'eclsig.h',
  'gmpxx.pxd',
  'homfly.pyx',
  'iml.pxd',
  'libecm.pyx',
  'm4ri.pxd',
  'm4rie.pxd',
  'meataxe.pxd',
  'meataxe.pyx',
  'sirocco.pyx',
  subdir: 'sage/libs',
)

extension_data = {
  'ecl': files('ecl.pyx'),
  'homfly': files('homfly.pyx'),
  'libecm': files('libecm.pyx'),
  'meataxe': files('meataxe.pyx'),
}

dependencies = [py_dep, cysignals, gc, gmp]

foreach name, pyx : extension_data
  deps = dependencies
  if name == 'ecl'
    deps += [ecl, maxima]
  elif name == 'meataxe'
    deps += [mtx]
  elif name == 'homfly'
    deps += [homfly]
  elif name == 'libecm'
    deps += [ecm]
  endif

  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/libs',
    install: true,
    include_directories: [inc_cpython, inc_rings],
    dependencies: deps,
  )

  all_deps_found = true
  foreach dep : deps
    if not dep.found()
      all_deps_found = false
      break
    endif
  endforeach
  if not all_deps_found
    configure_file(
      input: not_available,
      output: name + '.py',
      install_tag: 'python-runtime',
      install_dir: sage_install_dir / 'libs',
      install: true,
      copy: true,
    )
  endif
endforeach

extension_data_cpp = {
  'braiding': files('braiding.pyx'),
  'sirocco': files('sirocco.pyx'),
}

foreach name, pyx : extension_data_cpp
  deps = dependencies
  if name == 'braiding'
    deps += [braiding]
  elif name == 'sirocco'
    deps += [sirocco]
  endif
  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/libs',
    install: true,
    override_options: ['cython_language=cpp'],
    include_directories: [inc_cpython, inc_rings],
    dependencies: deps,
  )

  all_deps_found = true
  foreach dep : deps
    if not dep.found()
      all_deps_found = false
      break
    endif
  endforeach
  if not all_deps_found
    configure_file(
      input: not_available,
      output: name + '.py',
      install_tag: 'python-runtime',
      install_dir: sage_install_dir / 'libs',
      install: true,
      copy: true,
    )
  endif
endforeach

# Record in the config file whether or not optional packages were
# found, so that we don't have to look for them at runtime.
conf_data.set10('LIBBRAIDING_ENABLED', braiding.found())
conf_data.set10('LIBHOMFLY_ENABLED', homfly.found())
conf_data.set10('MEATAXE_ENABLED', mtx.found())
conf_data.set10('SIROCCO_ENABLED', sirocco.found())

subdir('arb')
subdir('coxeter3')
install_subdir('cremona', install_dir: sage_install_dir / 'libs')
subdir('eclib')
subdir('flint')
subdir('gap')
install_subdir('giac', install_dir: sage_install_dir / 'libs')
subdir('glpk')
subdir('gmp')
subdir('gsl')
subdir('highs')
subdir('lcalc')
subdir('linbox')
install_subdir('linkages', install_dir: sage_install_dir / 'libs')
install_subdir('lrcalc', install_dir: sage_install_dir / 'libs')
install_subdir('mpc', install_dir: sage_install_dir / 'libs')
install_subdir('mpfi', install_dir: sage_install_dir / 'libs')
install_subdir('mpfr', install_dir: sage_install_dir / 'libs')
subdir('mpmath')
install_subdir('mwrank', install_dir: sage_install_dir / 'libs')
subdir('ntl')
subdir('pari')
install_subdir('polybori', install_dir: sage_install_dir / 'libs')
subdir('singular')
subdir('symmetrica')
