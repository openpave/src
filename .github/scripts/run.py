#!/usr/bin/env python3
# Run a command for the GitHub workflow, and if it fails pick the errors
# out of what it printed and show them on the summary page of the run,
# where they can be read without opening the log.
#
#     python .github/scripts/run.py meson compile -C build
import re
import subprocess
import sys

# What a line with an error in it looks like, for the compilers, Ninja
# and Meson's tests.
ERROR = re.compile(r'\berror\b|\bFAILED\b|^\s*\d+/\d+ .*\b(FAIL|TIMEOUT)\b'
	r'|Traceback|AssertionError|undefined reference|ld: |Exception')
MOST = 10       # GitHub shows ten of these for a step.
AFTER = 6       # Lines to show after each one.

proc = subprocess.Popen(sys.argv[1:], stdout=subprocess.PIPE,
	stderr=subprocess.STDOUT, text=True, errors='replace')
lines = []
for line in proc.stdout:
	sys.stdout.write(line)
	sys.stdout.flush()
	lines.append(line.rstrip())
code = proc.wait()
if code != 0:
	shown, i = 0, 0
	while i < len(lines) and shown < MOST:
		if ERROR.search(lines[i]):
			text = '\n'.join(lines[i:i + 1 + AFTER])[:3000]
			# Newlines and percent signs have to be escaped.
			text = text.replace('%', '%25').replace('\r', '') \
				.replace('\n', '%0A')
			print(f'::error::{text}')
			shown += 1
			i += AFTER
		i += 1
	if not shown:
		text = '%0A'.join(l.replace('%', '%25') for l in lines[-20:])
		print(f'::error::{text}')
sys.exit(code)
