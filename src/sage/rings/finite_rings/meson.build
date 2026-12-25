py.install_sources(
  '__init__.py',
  'all.py',
  'conway_polynomials.py',
  'element_base.pxd',
  'element_base.pyi',
  'element_base.pyx',
  'element_givaro.pxd',
  'element_givaro.pyi',
  'element_givaro.pyx',
  'element_ntl_gf2e.pxd',
  'element_ntl_gf2e.pyi',
  'element_ntl_gf2e.pyx',
  'element_pari_ffelt.pxd',
  'element_pari_ffelt.pyi',
  'element_pari_ffelt.pyx',
  'finite_field_base.pxd',
  'finite_field_base.pyi',
  'finite_field_base.pyx',
  'finite_field_constructor.py',
  'finite_field_givaro.py',
  'finite_field_ntl_gf2e.py',
  'finite_field_pari_ffelt.py',
  'finite_field_prime_modn.py',
  'galois_group.py',
  'hom_finite_field.pxd',
  'hom_finite_field.pyx',
  'hom_finite_field_givaro.pxd',
  'hom_finite_field_givaro.pyx',
  'hom_prime_finite_field.pxd',
  'hom_prime_finite_field.pyx',
  'homset.py',
  'integer_mod.pxd',
  'integer_mod.pyi',
  'integer_mod.pyx',
  'integer_mod_limits.h',
  'integer_mod_ring.py',
  'maps_finite_field.py',
  'residue_field.pxd',
  'residue_field.pyx',
  'residue_field_givaro.pyx',
  'residue_field_ntl_gf2e.pyx',
  'residue_field_pari_ffelt.pyx',
  'stdint.pxd',
  subdir: 'sage/rings/finite_rings',
)

extension_data = {
  'element_base': files('element_base.pyx'),
  'element_pari_ffelt': files('element_pari_ffelt.pyx'),
  'finite_field_base': files('finite_field_base.pyx'),
  'hom_finite_field': files('hom_finite_field.pyx'),
  'hom_prime_finite_field': files('hom_prime_finite_field.pyx'),
  'integer_mod': files('integer_mod.pyx'),
  'residue_field': files('residue_field.pyx'),
  'residue_field_givaro': files('residue_field_givaro.pyx'),
  'residue_field_ntl_gf2e': files('residue_field_ntl_gf2e.pyx'),
  'residue_field_pari_ffelt': files('residue_field_pari_ffelt.pyx'),
}

foreach name, pyx : extension_data
  deps = [py_dep, cysignals, gmp]
  if name == 'element_pari_ffelt' or name == 'residue_field_pari_ffelt'
    deps += [cypari2]
  endif
  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/rings/finite_rings',
    install: true,
    include_directories: [
      inc_cpython,
      inc_ext,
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
      install_dir: sage_install_dir / 'rings/finite_rings',
      install: true,
      copy: true,
    )
  endif
endforeach

extension_data_cpp = {
  'element_givaro': files('element_givaro.pyx'),
  'element_ntl_gf2e': files('element_ntl_gf2e.pyx'),
  'hom_finite_field_givaro': files('hom_finite_field_givaro.pyx'),
}

foreach name, pyx : extension_data_cpp
  deps = [py_dep, cypari2, cysignals, givaro, gmp, m, ntl, pari]
  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/rings/finite_rings',
    install: true,
    override_options: ['cython_language=cpp'],
    include_directories: [
      inc_cpython,
      inc_ext,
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
      install_dir: sage_install_dir / 'rings/finite_rings',
      install: true,
      copy: true,
    )
  endif
endforeach

