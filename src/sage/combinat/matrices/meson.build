py.install_sources(
  '__init__.py',
  'all.py',
  'dancing_links.pyx',
  'dlxcpp.py',
  'hadamard_matrix.py',
  'hadamard_matrix_data.py',
  'hadamard_matrix_hanson_data.py',
  'hadamard_matrix_gsi.py',
  'hadamard_matrix_test.py',
  'latin.py',
  subdir: 'sage/combinat/matrices',
)

install_subdir(
  'hadamard_matrices',
  install_dir: sage_install_dir / 'combinat/matrices',
  install_tag: 'python-runtime',
  exclude_directories: ['__pycache__'],
)

extension_data_cpp = {'dancing_links': files('dancing_links.pyx')}

foreach name, pyx : extension_data_cpp
  py.extension_module(
    name,
    sources: pyx,
    subdir: 'sage/combinat/matrices',
    install: true,
    override_options: ['cython_language=cpp'],
    include_directories: [],
    dependencies: [py_dep, cysignals, gmp],
  )
endforeach
