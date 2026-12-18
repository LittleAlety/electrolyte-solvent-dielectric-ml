import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from uer.paths import workspace, asset_path

class PathsTest(unittest.TestCase):
    def test_relocated_workspace_and_environment_override(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d).resolve()
            config = root / 'configuration.json'
            config.write_text(json.dumps({'workspace_root':'research', 'assets':{'data':'assets'}}), encoding='utf-8')
            with patch.dict(os.environ, {}, clear=True):
                self.assertEqual(asset_path('data', config), root / 'research/assets')
            with patch.dict(os.environ, {'UER_WORKSPACE_ROOT':str(root/'elsewhere')}):
                self.assertEqual(workspace(config), root/'elsewhere')

if __name__ == '__main__': unittest.main()
