if not get_option('build-docs')
  subdir_done()
endif

warning(
  'Documentation building enabled, generating targets may be slow. To disable this, pass -Dbuild-docs=false.',
)

sphinx_check = py_module.find_installation(
  required: false,
  modules: ['sphinx', 'sphinxcontrib.bibtex'],
)
if not sphinx_check.found()
  warning(
    'Sphinx or sphinxcontrib-bibtex is not installed. Install the docs dependencies to build documentation.',
  )
  subdir_done()
endif

legacy_docs = get_option('legacy-docs')

doc_src = []
subdir('references')
subdir('el')
subdir('ca')
subdir('zh')
subdir('it')
subdir('common')
subdir('hu')
subdir('de')
subdir('en')
subdir('pt')
subdir('ru')
subdir('tr')
subdir('es')
subdir('fr')
subdir('ja')

# TODO: Migrate this completely to meson
doc_bootstrap = custom_target(
  'bootstrap',
  output: ['autogen'],
  command: [
    py,
    files('../../tools/bootstrap-docs.py'),
    meson.current_build_dir(),
  ],
  env: {'SAGE_ROOT': meson.global_source_root()},
  # doc_src is not really a dependency of the bootstrap, but we want to make sure
  # that all the source files are present before running the actual doc build
  # so let's collect all source-related targets here.
  depends: doc_src,
)

if legacy_docs
  references = run_command(
    py,
    [
      src / 'build-docs.py',
      '--no-prune-empty-dirs',
      '--all-documents',
      'reference',
      '--source',
      meson.current_source_dir(),
    ],
    check: true,
  ).stdout().strip()

  reference_inventory = []
  reference_html = []
  reference_pdf = []
  foreach type : ['inventory', 'html', 'pdf']
    # Keep the bibliography dependency within its format. The HTML and LaTeX
    # builders for this volume write to the same Sphinx environment file.
    bibliography = []
    foreach ref : references.splitlines()
      if '/' in ref
        short_ref = ref.split('/')[1]
      else
        short_ref = ref
      endif
      deps = []
      deps += [doc_bootstrap, doc_bibliographies]
      if short_ref == 'repl'
        deps += doc_src_repl
      endif
      if type == 'html' or type == 'pdf'
        deps += reference_inventory
      endif
      if short_ref != 'references'
        deps += bibliography
      endif
      if short_ref == 'reference_top'
        deps += reference_inventory
        if type == 'html'
          deps += reference_html
        elif type == 'pdf'
          deps += reference_pdf
        endif
      endif
      target = custom_target(
        'doc-' + type + '-reference-' + short_ref,
        output: [type + short_ref],
        command: [
          py,
          src / 'build-docs.py',
          '--no-prune-empty-dirs',
          '--no-pdf-links',
          ref,
          type,
          '-o',
          '@OUTDIR@',
          '--source',
          meson.current_build_dir(),
        ],
        depends: deps,
      )
      if short_ref == 'references'
        bibliography = [target]
      endif
      if type == 'inventory'
        reference_inventory += target
      elif type == 'html'
        reference_html += target
      elif type == 'pdf'
        reference_pdf += target
      endif
    endforeach
  endforeach

  other_documents = run_command(
    py,
    [
      src / 'build-docs.py',
      '--no-prune-empty-dirs',
      '--all-documents',
      'all',
      '--source',
      meson.current_source_dir(),
    ],
    check: true,
  ).stdout().strip()
  other_documents_inventory = []
  foreach doc : other_documents.splitlines()
    if doc in ['en/developer', 'en/installation']
      short_doc = doc.replace('/', '-')
      target = custom_target(
        'doc-inventory-other-' + short_doc,
        output: ['inventory' + short_doc],
        command: [
          py,
          src / 'build-docs.py',
          '--no-prune-empty-dirs',
          '--no-pdf-links',
          doc,
          'inventory',
          '-o',
          '@OUTDIR@',
          '--source',
          meson.current_build_dir(),
        ],
        depends: reference_inventory + [doc_bibliographies],
      )
      other_documents_inventory += target
    endif
  endforeach
  other_documents_html = []
  other_documents_pdf = []
  foreach type : ['html', 'pdf']
    foreach doc : other_documents.splitlines()
      short_doc = doc.replace('/', '-')
      target = custom_target(
        'doc-' + type + '-other-' + short_doc,
        output: [type + short_doc],
        command: [
          py,
          src / 'build-docs.py',
          '--no-prune-empty-dirs',
          '--no-pdf-links',
          doc,
          type,
          '-o',
          '@OUTDIR@',
          '--source',
          meson.current_build_dir(),
        ],
        depends: reference_inventory + other_documents_inventory + [
          doc_bibliographies,
        ],
      )
      if type == 'html'
        other_documents_html += target
      elif type == 'pdf'
        other_documents_pdf += target
      endif
    endforeach
  endforeach

  # Custom target for building the complete documentation
  alias_target('doc-html', [reference_html, other_documents_html])
  alias_target('doc-pdf', [reference_pdf, other_documents_pdf])
else
  source_dir = join_paths(meson.current_build_dir(), 'en')
  output_dir = join_paths(meson.current_build_dir(), 'html', 'en')
  sphinx_build_cmd = '''
import pathlib
import sys
from sphinx.cmd.build import build_main

src, outdir, stamp = sys.argv[1:4]
pathlib.Path(outdir).mkdir(parents=True, exist_ok=True)
result = build_main(['-b', 'html', src, outdir])
if result != 0:
    sys.exit(result)
pathlib.Path(stamp).touch()
'''
  doc_html = custom_target(
    'doc-html',
    output: ['doc-html.stamp'],
    input: doc_src,
    command: [
      py,
      '-c',
      sphinx_build_cmd,
      source_dir,
      output_dir,
      '@OUTPUT@',
    ],
    depends: doc_bootstrap,
  )
endif
