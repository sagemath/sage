py.install_sources(
  'CA_template.pxi',
  'CA_template_header.pxi',
  'CR_template.pxi',
  'CR_template_header.pxi',
  'FM_template.pxi',
  'FM_template_header.pxi',
  'FP_template.pxi',
  'FP_template_header.pxi',
  '__init__.py',
  'all.py',
  'common_conversion.pxd',
  'common_conversion.pyx',
  'eisenstein_extension_generic.py',
  'factory.py',
  'generic_nodes.py',
  'lattice_precision.py',
  'local_generic.py',
  'local_generic_element.pxd',
  'local_generic_element.pyx',
  'misc.py',
  'morphism.pxd',
  'morphism.pyx',
  'padic_ZZ_pX_CA_element.pxd',
  'padic_ZZ_pX_CA_element.pyx',
  'padic_ZZ_pX_CR_element.pxd',
  'padic_ZZ_pX_CR_element.pyx',
  'padic_ZZ_pX_FM_element.pxd',
  'padic_ZZ_pX_FM_element.pyx',
  'padic_ZZ_pX_element.pxd',
  'padic_ZZ_pX_element.pyx',
  'padic_base_generic.py',
  'padic_base_leaves.py',
  'padic_capped_absolute_element.pxd',
  'padic_capped_absolute_element.pyx',
  'padic_capped_relative_element.pxd',
  'padic_capped_relative_element.pyx',
  'padic_ext_element.pxd',
  'padic_ext_element.pyx',
  'padic_extension_generic.py',
  'padic_extension_leaves.py',
  'padic_fixed_mod_element.pxd',
  'padic_fixed_mod_element.pyx',
  'padic_floating_point_element.pxd',
  'padic_floating_point_element.pyx',
  'padic_generic.py',
  'padic_generic_element.pxd',
  'padic_generic_element.pyx',
  'padic_lattice_element.py',
  'padic_lattice_element_test.py',
  'padic_printing.pxd',
  'padic_printing.pyx',
  'padic_relaxed_element.pxd',
  'padic_relaxed_element.pyx',
  'padic_relaxed_errors.pxd',
  'padic_relaxed_errors.pyx',
  'padic_template_element.pxi',
  'padic_template_element_header.pxi',
  'padic_valuation.py',
  'pow_computer.pxd',
  'pow_computer.pyx',
  'pow_computer_ext.pxd',
  'pow_computer_ext.pyx',
  'pow_computer_flint.pxd',
  'pow_computer_flint.pyx',
  'pow_computer_relative.pxd',
  'pow_computer_relative.pyx',
  'precision_error.py',
  'qadic_flint_CA.pxd',
  'qadic_flint_CA.pyx',
  'qadic_flint_CR.pxd',
  'qadic_flint_CR.pyx',
  'qadic_flint_FM.pxd',
  'qadic_flint_FM.pyx',
  'qadic_flint_FP.pxd',
  'qadic_flint_FP.pyx',
  'relative_extension_leaves.py',
  'relative_ramified_CA.pxd',
  'relative_ramified_CA.pyx',
  'relative_ramified_CR.pxd',
  'relative_ramified_CR.pyx',
  'relative_ramified_FM.pxd',
  'relative_ramified_FM.pyx',
  'relative_ramified_FP.pxd',
  'relative_ramified_FP.pyx',
  'relaxed_template.pxi',
  'relaxed_template_header.pxi',
  'tests.py',
  'tutorial.py',
  'unramified_extension_generic.py',
  'witt_vector.py',
  'witt_vector_ring.py',
  subdir: 'sage/rings/padics',
)

extension_data = {
  'common_conversion': files('common_conversion.pyx'),
  'local_generic_element': files('local_generic_element.pyx'),
  'morphism': files('morphism.pyx'),
  'padic_capped_absolute_element': files('padic_capped_absolute_element.pyx'),
  'padic_capped_relative_element': files('padic_capped_relative_element.pyx'),
  'padic_fixed_mod_element': files('padic_fixed_mod_element.pyx'),
  'padic_floating_point_element': files('padic_floating_point_element.pyx'),
  'padic_generic_element': files('padic_generic_element.pyx'),
  'padic_relaxed_element': files('padic_relaxed_element.pyx'),
  'padic_relaxed_errors': files('padic_relaxed_errors.pyx'),
  'qadic_flint_CA': files('qadic_flint_CA.pyx'),
  'qadic_flint_CR': files('qadic_flint_CR.pyx'),
  'qadic_flint_FM': files('qadic_flint_FM.pyx'),
  'qadic_flint_FP': files('qadic_flint_FP.pyx'),
  'relative_ramified_CA': files('relative_ramified_CA.pyx'),
  'relative_ramified_CR': files('relative_ramified_CR.pyx'),
  'relative_ramified_FM': files('relative_ramified_FM.pyx'),
  'relative_ramified_FP': files('relative_ramified_FP.pyx'),
}

foreach name, pyx : extension_data
  deps = [py_dep, cysignals, gmp]
  if name.startswith('qadic_flint')
    deps += [cypari2, flint]
  elif name == 'padic_capped_absolute_element' or name == 'padic_floating_point_element' or name == 'padic_fixed_mod_element' or name == 'common_conversion' or name.startswith(
    'relative_ramified',
  ) or name == 'padic_template_element' or name == 'padic_capped_relative_element'
    deps += [cypari2]
  elif name == 'padic_ext_element'
    deps += [ntl]
  elif name == 'padic_generic_element'
    deps += [
      ntl,  # Indirect dependency
    ]
  elif name == 'padic_relaxed_element'
    deps += [flint]
    if is_windows
      # error C2143: syntax error: missing ')' before '*'
      continue
    endif
  endif
  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/rings/padics',
    install: true,
    include_directories: [
      inc_cpython,
      inc_ext,
      inc_flint,
      inc_ntl,
      inc_rings,
      inc_rings_finite,
      inc_src,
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
      install_dir: sage_install_dir / 'rings/padics',
      install: true,
      copy: true,
    )
  endif
endforeach

extension_data_cpp = {
  'padic_ZZ_pX_CA_element': files('padic_ZZ_pX_CA_element.pyx'),
  'padic_ZZ_pX_CR_element': files('padic_ZZ_pX_CR_element.pyx'),
  'padic_ZZ_pX_FM_element': files('padic_ZZ_pX_FM_element.pyx'),
  'padic_ZZ_pX_element': files('padic_ZZ_pX_element.pyx'),
  'padic_ext_element': files('padic_ext_element.pyx'),
  'padic_printing': files('padic_printing.pyx'),
  'pow_computer': files('pow_computer.pyx'),
  'pow_computer_ext': files('pow_computer_ext.pyx'),
  'pow_computer_flint': files('pow_computer_flint.pyx'),
  'pow_computer_relative': files('pow_computer_relative.pyx'),
}

foreach name, pyx : extension_data_cpp
  deps = [py_dep, cysignals, gmp, ntl]
  if name == 'pow_computer_flint'
    deps += [flint]
  elif name == 'padic_ZZ_pX_CA_element' or name == 'padic_ZZ_pX_CR_element' or name == 'padic_ZZ_pX_FM_element'
    deps += [cypari2]
  endif
  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/rings/padics',
    install: true,
    override_options: ['cython_language=cpp'],
    include_directories: [
      inc_cpython,
      inc_ext,
      inc_flint,
      inc_ntl,
      inc_rings,
      inc_rings_finite,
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
      install_dir: sage_install_dir / 'rings/padics',
      install: true,
      copy: true,
    )
  endif
endforeach

