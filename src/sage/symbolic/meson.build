inc_ginac = include_directories('ginac')
inc_pynac = include_directories('.')

py.install_sources(
  '__init__.py',
  'all.py',
  'assumptions.py',
  'benchmark.py',
  'callable.py',
  'callable.pyi',
  'comparison_impl.pxi',
  'comparison_impl.pyi',
  'complexity_measures.py',
  'constants.py',
  'constants_c_impl.pxi',
  'constants_c_impl.pyi',
  'expression.pxd',
  'expression.pyx',
  'expression_conversion_algebraic.py',
  'expression_conversion_sympy.py',
  'expression_conversions.py',
  'function.pxd',
  'function.pyi',
  'function.pyx',
  'function_factory.py',
  'function_factory.pyi',
  'gamma_products.py',
  'getitem_impl.pxi',
  'getitem_impl.pyi',
  'maxima_wrapper.py',
  'operators.py',
  'operators.pyi',
  'pynac.pxi',
  'pynac_constant_impl.pxi',
  'pynac_constant_impl.pyi',
  'pynac_function_impl.pxi',
  'pynac_function_impl.pyi',
  'pynac_impl.pxi',
  'pynac_wrap.h',
  'random_tests.py',
  'relation.py',
  'ring.pxd',
  'ring.pyi',
  'ring.pyx',
  'rootsum.py',
  'series_impl.pxi',
  'series_impl.pyi',
  'subring.py',
  'substitution_map_impl.pxi',
  'symbols.py',
  'tests.py',
  'units.py',
  subdir: 'sage/symbolic',
)

extension_data = {'function': files('function.pyx'), 'ring': files('ring.pyx')}

foreach name, pyx : extension_data
  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/symbolic',
    install: true,
    include_directories: [
      inc_cpython,
      inc_ext,
      inc_ginac,
      inc_gsl,
      inc_pynac,
      inc_rings,
    ],
    dependencies: [py_dep, cysignals, gmp],
  )
endforeach

extension_data_cpp = {
  'expression': files(
    'expression.pyx',
    'ginac/add.cpp',
    'ginac/archive.cpp',
    'ginac/assume.cpp',
    'ginac/basic.cpp',
    'ginac/cmatcher.cpp',
    'ginac/constant.cpp',
    'ginac/context.cpp',
    'ginac/ex.cpp',
    'ginac/expair.cpp',
    'ginac/expairseq.cpp',
    'ginac/exprseq.cpp',
    'ginac/fderivative.cpp',
    'ginac/function.cpp',
    'ginac/function_info.cpp',
    'ginac/infinity.cpp',
    'ginac/infoflagbase.cpp',
    'ginac/inifcns.cpp',
    'ginac/inifcns_comb.cpp',
    'ginac/inifcns_gamma.cpp',
    'ginac/inifcns_hyperb.cpp',
    'ginac/inifcns_hyperg.cpp',
    'ginac/inifcns_nstdsums.cpp',
    'ginac/inifcns_orthopoly.cpp',
    'ginac/inifcns_trans.cpp',
    'ginac/inifcns_trig.cpp',
    'ginac/inifcns_zeta.cpp',
    'ginac/lst.cpp',
    'ginac/matrix.cpp',
    'ginac/mpoly-ginac.cpp',
    'ginac/mpoly-singular.cpp',
    'ginac/mpoly.cpp',
    'ginac/mul.cpp',
    'ginac/normal.cpp',
    'ginac/numeric.cpp',
    'ginac/operators.cpp',
    'ginac/order.cpp',
    'ginac/power.cpp',
    'ginac/print.cpp',
    'ginac/pseries.cpp',
    'ginac/py_funcs.cpp',
    'ginac/registrar.cpp',
    'ginac/relational.cpp',
    'ginac/remember.cpp',
    'ginac/sum.cpp',
    'ginac/symbol.cpp',
    'ginac/templates.cpp',
    'ginac/upoly-ginac.cpp',
    'ginac/useries.cpp',
    'ginac/utils.cpp',
    'ginac/wildcard.cpp',
  ),
}

foreach name, pyx : extension_data_cpp
  deps = [py_dep, cysignals, gmp, gsl, flint, singular_factory]
  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/symbolic',
    install: true,
    override_options: ['cython_language=cpp'],
    include_directories: [
      inc_cpython,
      inc_ext,
      inc_ginac,
      inc_gsl,
      inc_pynac,
      inc_rings,
      include_directories('../libs/gmp'),
    ],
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
      install_dir: sage_install_dir / 'symbolic',
      install: true,
      copy: true,
    )
  endif
endforeach

install_subdir('integration', install_dir: sage_install_dir / 'symbolic')
