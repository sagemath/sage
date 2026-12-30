"""Test package selection by make download-configured without contacting a mirror."""

import re
import shutil
import subprocess
import unittest
from pathlib import Path


@unittest.skipUnless(shutil.which('make'), 'GNU make is required')
class DownloadConfiguredTestCase(unittest.TestCase):
    def download_command(self, enabled, options='', extra_deps=''):
        template = Path(__file__).resolve().parents[1] / 'make/Makefile.in'
        packages = 'core addon dependency wheel system unused docs'
        config = {
            'SHELL': '/bin/bash',
            'SAGE_BUILT_PACKAGES': 'core addon dependency wheel unused docs',
            'SAGE_DUMMY_PACKAGES': 'system',
            'SAGE_OPTIONAL_INSTALLED_PACKAGES': enabled,
            'SAGE_NORMAL_PACKAGES': packages,
            'SAGE_PACKAGE_TREES': '\n'.join(
                f'trees_{pkg} = SAGE_LOCAL' for pkg in packages.split() if pkg != 'docs'
            ) + '\ntrees_docs = SAGE_DOCS',
            'SAGE_PACKAGE_DEPENDENCIES': (
                f'deps_addon = dependency {extra_deps} | system\n'
                'deps_dependency = | wheel docs\n'
                'deps_wheel = dependency\n'
                'deps_system = unused\n'
                'vers_system = 1.2.3\n'
            ),
            'SAGE_SPKG_OPTIONS': options,
        }
        makefile = re.sub(r'@(\w+)@', lambda m: config.get(m[1], ''), template.read_text())
        result = subprocess.run(
            ['make', '-sn', '-f', '-', 'SAGE_LOCAL=/local', 'SAGE_PKGCONFIG=dummy',
             'download-configured'],
            input=makefile, text=True, capture_output=True, check=True,
        )
        return result.stdout.split()

    def test_enabled_optional_package(self):
        self.assertEqual(self.download_command('core addon system docs', '-o'),
                         ['sage-package', 'download', '--allow-upstream',
                          'addon', 'core', 'dependency', 'wheel'])

    def test_explicit_stamp_for_system_package(self):
        stamp = '$(SAGE_LOCAL)/$(SPKG_INST_RELDIR)/system-$(vers_system)'
        self.assertEqual(self.download_command('addon', extra_deps=stamp),
                         ['sage-package', 'download', 'addon', 'dependency',
                          'system', 'unused', 'wheel'])

    def test_disabled_optional_package(self):
        self.assertEqual(self.download_command('core system docs'),
                         ['sage-package', 'download', 'core'])
