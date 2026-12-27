"""Increment the patch number once for a bundle correction."""
from pathlib import Path
import re
import sys

root = Path(__file__).resolve().parents[1]
header = root / 'include/gems/gems.hpp'
source = header.read_text(encoding='utf-8')
version = re.search(r'version\[\] = "(\d+\.\d+\.\d+)"', source).group(1)
prefix, patch = version.rsplit('.', 1)
new = f'{prefix}.{int(patch) + 1}'
if len(sys.argv) != 2 or not sys.argv[1].strip():
    sys.exit('Usage: python tools/bump_patch.py "Describe the correction"')
updates = {}
for path in [header, root / 'README.md', root / 'CMakeLists.txt']:
    text = path.read_text(encoding='utf-8')
    if version not in text:
        sys.exit(f'Version mismatch in {path}')
    updates[path] = text.replace(version, new)
log = root / 'CHANGELOG.md'
head, body = log.read_text(encoding='utf-8').split('\n', 1)
updates[log] = f'{head}\n\n## {new}\n\n- {sys.argv[1].strip()}\n{body}'
for path, text in updates.items():
    path.write_text(text, encoding='utf-8')
print(new)
