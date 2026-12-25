"""Exercise eclib and FLINT selection without configuring all of Sage.

The system pkg-config metadata and fallback are fixtures; the dependency call
and wrap metadata are taken from the Sage build. Building and testing the real
fallback additionally requires FLINT, NTL and PARI.
"""

import configparser
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


@unittest.skipUnless(sys.platform in ('darwin', 'linux', 'freebsd')
                     and all(shutil.which(tool) for tool in ('cc', 'meson', 'pkg-config')),
                     'a supported system with cc, meson and pkg-config is required')
class EclibMesonTestCase(unittest.TestCase):
    def check_selection(self, system_version, expected, *, option='auto',
                        arguments=(), windows=False, succeeds=True,
                        system_flint=True, other_flint_consumer=None):
        source = Path(__file__).resolve().parents[2]
        build = (source / 'src/meson.build').read_text()
        start = build.index('singular = dependency(')
        end = build.index('# Cannot be found via pkg-config\nntl', start)
        dependency = build[start:end]
        # The matrix API check requires real eclib and FLINT. The loader
        # check below runs unchanged with the fixture libraries.
        dependency = dependency[:dependency.index("if ec.found() and ec.version()")]
        wrap = configparser.ConfigParser()
        wrap.read(source / 'subprojects/eclib.wrap')
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            pc = root / 'pkgconfig'
            pc.mkdir()
            include_dir = root / 'include'
            (include_dir / 'flint').mkdir(parents=True)
            (include_dir / 'flint/flint.h').write_text(
                '#define FLINT_VERSION "3.6.0"\nextern char flint_version[];\n'
                'void flint_cleanup(void);\n'
            )
            suffix = '.dylib' if sys.platform == 'darwin' else '.so'
            flint_fixture = 'char flint_version[] = "3.6.0"; void flint_cleanup(void) {}'
            flint = self.build_library(root, f'libflint{suffix}', flint_fixture)
            if system_flint:
                (pc / 'flint.pc').write_text(
                    'Name: flint\nDescription: FLINT selection fixture\n'
                    f'Version: 3.6.0\nLibs: {flint}\nCflags: -I{include_dir}\n')
            other_flint = flint
            if other_flint_consumer:
                other = root / 'other'
                other.mkdir()
                other_flint = self.build_library(other, f'libflint{suffix}', flint_fixture)
            if not windows:
                singular = self.build_library(root, f'libSingular{suffix}',
                                               'void flint_cleanup(void); void singular(void) { flint_cleanup(); }',
                                               other_flint if other_flint_consumer == 'singular' else flint)
                (pc / 'Singular.pc').write_text(
                    'Name: Singular\nDescription: Singular selection fixture\n'
                    f'Version: 4.4.1\nLibs: {singular}\nCflags:\n')
            if system_version is not None:
                eclib = self.build_library(root, f'libec{suffix}',
                                           'void flint_cleanup(void); void eclib(void) { flint_cleanup(); }',
                                           other_flint if other_flint_consumer == 'eclib' else flint)
                (pc / 'eclib.pc').write_text(
                    'Name: eclib\nDescription: eclib selection fixture\n'
                    f'Version: {system_version}\nLibs: {eclib}\nCflags:\n')
            fallback = root / 'subprojects' / wrap['wrap-file']['directory']
            fallback.mkdir(parents=True)
            shutil.copy2(source / 'subprojects/eclib.wrap', root / 'subprojects')
            (fallback / 'meson.build').write_text("""
project('eclib', version: '20250627')
eclib_dep = declare_dependency(version: meson.project_version(), dependencies: dependency('sage-flint'))
meson.override_dependency('eclib', eclib_dep)
""")
            singular_fallback = root / 'subprojects' / 'singular'
            singular_fallback.mkdir()
            (singular_fallback / 'meson.build').write_text(
                "project('Singular')\nfactory_dep = dependency('sage-flint')\n")
            (root / 'sage/libs/eclib').mkdir(parents=True)
            shutil.copy2(source / 'src/sage/libs/eclib/check_flint.c', root / 'sage/libs/eclib')
            (root / 'meson.options').write_text(
                "option('eclib', type: 'feature', value: 'auto')\n")
            (root / 'meson.build').write_text(
                "project('eclib-selection', ['c', 'cpp'], meson_version: '>=1.11.2')\n"
                "cc = meson.get_compiler('c')\nfs = import('fs')\n"
                f"is_windows = {'true' if windows else 'false'}\n"
                + dependency + """
if ec.found()
  message('SELECTED: ' + ec.type_name() + ' ' + ec.version())
else
  message('SELECTED: disabled')
endif
""")
            env = os.environ.copy()
            env['PKG_CONFIG_LIBDIR'] = str(pc)
            env['PKG_CONFIG_PATH'] = ''
            result = subprocess.run(
                ['meson', 'setup', str(root / 'build'), str(root),
                 f'-Declib={option}', '--wrap-mode=nodownload', *arguments],
                env=env, capture_output=True, text=True, timeout=60, check=False,
            )
            output = result.stdout + result.stderr
            self.assertEqual(result.returncode == 0, succeeds, output)
            if expected is not None:
                self.assertIn('SELECTED: ' + expected if succeeds else expected, output)

    @staticmethod
    def build_library(directory, name, code, *dependencies):
        library = directory / name
        source = library.with_suffix('.c')
        source.write_text(code)
        identity = (f'-Wl,-install_name,{library}' if sys.platform == 'darwin'
                    else f'-Wl,-soname,{library}')
        subprocess.run(['cc', '-shared', '-fPIC', identity, str(source),
                        *(str(dep) for dep in dependencies), '-o', str(library)],
                       check=True, capture_output=True)
        return library

    def test_compatible_system(self):
        # Include the old version reported by some compatible conda packages.
        for version in ('20231211', '20250122', '20250627', '20261021', '20261022'):
            with self.subTest(version=version):
                self.check_selection(version, 'pkgconfig ' + version)

    def test_incompatible_or_missing_system(self):
        for version in ('20231210', '20260422', '20260707', '20261019', None):
            with self.subTest(version=version):
                self.check_selection(version, 'internal 20250627')

    def test_disabled(self):
        for version in ('20250627', '20260707', '20261021', None):
            with self.subTest(version=version):
                self.check_selection(version, 'disabled', option='disabled')

    def test_enabled(self):
        self.check_selection('20260707', 'internal 20250627', option='enabled')

    def test_forced_fallback(self):
        for version in ('20250627', '20261021'):
            with self.subTest(version=version):
                self.check_selection(version, 'internal 20250627', arguments=('--force-fallback-for=eclib',))

    def test_bundled_flint_and_system_singular_are_rejected(self):
        message = 'Cannot use bundled FLINT with system eclib or Singular.'
        self.check_selection(None, message, system_flint=False, succeeds=False)
        for arguments in (('--force-fallback-for=flint',), ('--wrap-mode=forcefallback',)):
            with self.subTest(arguments=arguments):
                self.check_selection('20250627', message, arguments=arguments, succeeds=False)

    def test_second_flint_is_rejected_before_eclib_fallback(self):
        self.check_selection('20250627', 'must use the same shared FLINT',
                             arguments=('--force-fallback-for=eclib',),
                             other_flint_consumer='singular', succeeds=False)

    def test_second_flint_is_rejected_for_both_system_eclib_versions(self):
        for version in ('20250627', '20261021'):
            with self.subTest(version=version):
                self.check_selection(version, 'must use the same shared FLINT',
                                     other_flint_consumer='eclib', succeeds=False)

    def test_no_fallback(self):
        self.check_selection('20260707', 'disabled',
                             arguments=('--wrap-mode=nofallback',))
        self.check_selection('20260707', None, option='enabled', succeeds=False,
                             arguments=('--wrap-mode=nofallback',))

    def test_no_automatic_fallback_on_windows(self):
        self.check_selection(None, 'disabled', windows=True)


@unittest.skipUnless(sys.platform.startswith('linux') and shutil.which('cc'),
                     'a Linux C compiler is required')
class EclibFlintTestCase(unittest.TestCase):
    def test_shared_provider(self):
        source = Path(__file__).resolve().parents[2] / 'src/sage/libs/eclib/check_flint.c'
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / 'flint').mkdir()
            (root / 'flint/flint.h').write_text(
                '#define FLINT_VERSION "3.6.0"\nextern char flint_version[];\nvoid flint_cleanup(void);\n')
            sample = root / 'sample.c'
            for soname, version in [('libflint.so.24', '3.6.0'), ('libflint.so.20', '3.2.2')]:
                sample.write_text(f'char flint_version[] = "{version}";\nvoid flint_cleanup(void) {{}}\n')
                subprocess.run(
                    ['cc', '-shared', '-fPIC', f'-Wl,-soname,{soname}',
                     str(sample), '-o', str(root / soname)],
                    check=True, capture_output=True,
                )
            for sonames, expected in [
                (['libflint.so.24'], 0),
                (['libflint.so.20'], 1),
                (['libflint.so.24', 'libflint.so.20'], 1),
            ]:
                with self.subTest(libraries=sonames):
                    probe = root / 'probe'
                    subprocess.run(
                        ['cc', '-fPIC', '-I', str(root), str(source), '-Wl,--no-as-needed',
                         f'-Wl,-rpath,{root}', *(str(root / name) for name in sonames),
                         '-ldl', '-o', str(probe)],
                        check=True, capture_output=True,
                    )
                    result = subprocess.run([str(probe)], check=False, timeout=10)
                    self.assertEqual(result.returncode, expected)


if __name__ == '__main__':
    unittest.main()
