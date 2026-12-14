#!/usr/bin/env python3
#
#	DCPSVG.PY - Make the templates for the DCP plots and report.
#
#	The contents of this file are subject to the Academic Development
#	and Distribution License Version 1.0 (the "License"); you may not
#	use this file except in compliance with the License.  You should
#	have received a copy of the License with this file.  If you did not
#	then please contact whoever distributed this file too you, since
#	they may be in violation of the License, and this may affect your
#	rights under the License.
#
#	Software distributed under the License is distributed on an "AS IS"
#	basis, WITHOUT WARRANTY OF ANY KIND, either express or implied. See
#	the License for the specific language governing rights and
#	limitations under the License.
#
#	The Initial Developer of the Original Software is Jeremy Lea.
#
#	Portions Copyright (C) 2006-2026 OpenPave.org.
#
#	Contributor(s): Jeremy Lea <reg@openpave.org>.
#
#	Purpose:
#		A DCP test is drawn as two plots, which are SVG images, and
#		these are also used in a report, which is an HTML page.  Nearly
#		all of each of these (the headings, axes, grids, scales and the
#		standard pavement balance curves) is the same for every test.
#		This writes those parts as templates in a C++ header, which
#		dcp.cpp fills in.  The places to fill in are names in double
#		braces.
#
#		The relationships between the penetration rate and the other
#		soil properties set the scales under the layer strength
#		diagram, so those are read from the DCP_* constants in dcp.h.
#
#	Usage:
#		python dcpsvg.py dcp.h dcpsvg.h
#

import re
import sys
from math import log10

# Get the constants from the C++ header, so that there is only one copy.
with open(sys.argv[1]) as f:
	DCP = {name: float(value) for name, value in
		re.findall(r'^#define\s+DCP_(\w+)\s+(\S+)', f.read(), re.M)}

# The relationships between the penetration rate (DN, in mm/blow) and
# other properties, which are described in dcp.h.
EMOD_A, EMOD_B = DCP['EMOD_A'], DCP['EMOD_B']
CBR_A, CBR_B = DCP['CBR_A'], DCP['CBR_B']
UCS_A, UCS_B = DCP['UCS_A'], DCP['UCS_B']

def dn_from_emod(e):
	return 10**((log10(e) - EMOD_A)/EMOD_B)

def dn_from_cbr(cbr):
	return dn_from_emod(10**(CBR_A + CBR_B*log10(cbr)))

def dn_from_ucs(ucs):
	return 10**(UCS_A + UCS_B*log10(ucs))

# The analysis is over this depth (mm).
DEPTH = int(DCP['DEPTH'])

def spbc(b, depth):
	"""The standard pavement balance curve, as a percentage of DSN800."""
	d = 100.0*depth/DEPTH
	return d*(400*b + (100 - b)**2)/(4*b*d + (100 - b)**2)

# The two plots are the same size, so that they can sit side by side.
# The data in each is drawn inside a nested SVG element, which clips it
# and puts the origin at the corner of the plot, so dcp.cpp only needs
# to know these scales:
#     100 percent or blows across the balance curve,
#     three decades of DN across the layer strength diagram, starting
#     from 0.1 mm/blow, and
#     the whole depth down both of them.
W, H = 388, 446
PLOT = 300
X0, Y0 = 72, 70

# All of the colours are here, and are greys so that the plots can be
# used in a document.  They also work when they are placed inline in a
# dark mode web page.
STYLE = """.dcp{font-family:'Fira Sans',Arial,sans-serif;font-size:11px;font-variant-numeric:tabular-nums;fill:#000}
.dcp .bg{fill:#fff}
.dcp .h{font-size:13px;font-weight:600}
.dcp .m{fill:#555}
.dcp .s{font-size:9.5px}
.dcp .e{text-anchor:end}
.dcp .c{text-anchor:middle}
.dcp .halo{paint-order:stroke;stroke:#fff;stroke-width:3px}
.dcp path,.dcp rect.axis{fill:none}
.dcp .grid{stroke:#ccc}
.dcp .grid2{stroke:#e6e6e6}
.dcp .axis{stroke:#666}
.dcp .ref{stroke:#aaa;stroke-width:.75}
.dcp .d1{stroke:#000;stroke-width:2.5;stroke-linejoin:round}
.dcp .d2{stroke:#888;stroke-width:2.5;stroke-dasharray:6 3}
.dcp .d3{stroke:#666;stroke-width:1;stroke-linejoin:round}
.dcp .d4{stroke:#000;stroke-width:1.5;stroke-dasharray:8 2 2 2}
.dark .dcp{fill:#fff}
.dark .dcp .bg{fill:#222}
.dark .dcp .m{fill:#ccc}
.dark .dcp .halo{stroke:#222}
.dark .dcp .grid{stroke:#555}
.dark .dcp .grid2{stroke:#3a3a3a}
.dark .dcp .axis{stroke:#aaa}
.dark .dcp .ref{stroke:#777}
.dark .dcp .d1{stroke:#fff}
.dark .dcp .d2{stroke:#888}
.dark .dcp .d3{stroke:#aaa}
.dark .dcp .d4{stroke:#fff}
"""

# The report is always printed, so it is not given a dark mode.
REPORT_STYLE = """body{margin:0;background:#fff}
.dcp-report{box-sizing:border-box;max-width:800px;margin:0 auto;padding:20px;font:11px/1.4 'Fira Sans',Arial,sans-serif;font-variant-numeric:tabular-nums;color:#000;background:#fff}
.dcp-report h1,.dcp-report h2{font-size:13px;font-weight:600;text-align:center;margin:0 0 6px}
.dcp-report section{border-top:1px solid #999;padding:10px 0 14px}
.dcp-report dl{display:grid;grid-template-columns:repeat(4,1fr);gap:4px 12px;margin:0 0 12px}
.dcp-report dl .w{grid-column:span 2}
.dcp-report dt{display:inline;color:#555}
.dcp-report dt::after{content:': '}
.dcp-report dd{display:inline;margin:0}
.dcp-report sub{font-size:8px}
.dcp-report table{border-collapse:collapse;width:100%}
.dcp-report table.design{width:auto}
.dcp-report th,.dcp-report td{text-align:right;padding:1px 0 1px 16px;font-weight:400}
.dcp-report th{font-weight:600;vertical-align:bottom;padding-bottom:3px}
.dcp-report th span{display:block;font-weight:400;color:#555}
.dcp-report td.b{font-weight:600}
.dcp-report .plots{display:flex;justify-content:space-between}
.dcp-report svg{width:49%;height:auto}
@page{margin:15mm}
@media print{.dcp-report{max-width:none;padding:0}.dcp-report section{break-inside:avoid}}
"""

out = []

def n(v):
	return '%g' % v

def text(x, y, cls, s):
	out.append("<text x='%s' y='%s'%s>%s</text>" % (n(x), n(y),
		(" class='%s'" % cls if cls else ''), s))

def legend(entries):
	"""The legend, on one line under the title."""
	x, y = X0, 30
	for cls, name, wrap in entries:
		s = "<path class='%s' d='M%s,%sh14'/><text x='%s' y='%s' class='s'>%s</text>" \
			% (cls, n(x), n(y - 3.5), n(x + 18), n(y), name)
		out.append(wrap % s if wrap else s)
		# We have no font metrics, so guess at the width of the name.
		x += 18 + 4.9*len(re.sub(r'{{\w+}}', '00', name)) + 10
	if x - 10 > X0 + PLOT:
		sys.exit('The legend is too wide')

def start(name):
	"""The start of a plot, with its title."""
	del out[:]
	out.append("<svg xmlns='http://www.w3.org/2000/svg' class='dcp' role='img' "
		"aria-label='%s' viewBox='0 0 %d %d' width='%d' height='%d'>"
		% (name, W, H, W, H))
	out.append('{{style}}')
	out.append("<rect class='bg' width='%d' height='%d'/>" % (W, H))
	text(X0, 14, 'h', name)

def axis(top, values, at, name):
	"""The numbers and name for the scale along the top or bottom."""
	for v in values:
		text(X0 + at(v), (Y0 - 6 if top else Y0 + PLOT + 13), 'c', n(v))
	text(X0 + PLOT/2, (Y0 - 20 if top else Y0 + PLOT + 27), 'c', name)

def frame(grid, grid2=''):
	"""The grid, the depth scale and the box around a plot."""
	for d in range(100, DEPTH, 100):
		grid += 'M%s,%sh%s' % (n(X0), n(Y0 + PLOT*d/DEPTH), n(PLOT))
	if grid2:
		out.append("<path class='grid2' d='%s'/>" % grid2)
	out.append("<path class='grid' d='%s'/>" % grid)
	for d in range(0, DEPTH + 1, 100):
		text(X0 - 5, Y0 + PLOT*d/DEPTH + 3.5, 'e', d)
	out.append("<text class='c' transform='translate(%s,%s) rotate(-90)'>"
		"Pavement depth (mm)</text>" % (n(X0 - 38), n(Y0 + PLOT/2)))
	out.append("<rect class='axis' x='%s' y='%s' width='%s' height='%s'/>"
		% (n(X0), n(Y0), n(PLOT), n(PLOT)))

def data(paths):
	"""The lines on a plot."""
	out.append("<svg x='%d' y='%d' width='%d' height='%d'>" % (X0, Y0, PLOT, PLOT))
	out.extend(paths)
	out.append('</svg>')

def scale(y, name, values, dn, up=False):
	"""An extra scale below the layer strength diagram, with the ticks
	and numbers either above or below the line."""
	at = [X0 + PLOT/3*(log10(dn(v)) + 1) for v in values]
	out.append("<path class='axis' d='M%s,%sh%s%s'/>" % (n(X0), n(y), n(PLOT),
		''.join('M%s,%sv%s' % (n(a), n(y), ('-4' if up else '4')) for a in at)))
	for a, v in zip(at, values):
		text(a, (y - 7 if up else y + 13), 'c s', v)
	text(X0 - 8, (y - 4 if up else y + 11), 'e s', name)

def finish():
	out.append('</svg>')
	return list(out)

# The balance curve, on top of the standard pavement balance curves, with
# what it means underneath.
start('Balance curve')
legend([('d1', '% of DSN800', None), ('d3', 'Blows', None),
	('d2', 'Standard curve for B', None)])
pct = lambda v: PLOT/100*v
axis(True, range(0, 101, 20), pct, 'Number of blows')
axis(False, range(0, 101, 20), pct,
	"% of DSN<tspan dy='3' font-size='8'>800</tspan>")
frame(''.join('M%s,%sv%s' % (n(X0 + pct(v)), n(Y0), n(PLOT))
	for v in range(20, 100, 20)))
ref = ''
for b in range(-90, 100, 10):
	for i, d in enumerate(range(0, DEPTH + 1, 25)):
		ref += '%s%.1f,%.1f' % ('L' if i else 'M', pct(spbc(b, d)), PLOT*d/DEPTH)
data(["<path class='ref' d='%s'/>" % ref.replace('.0', '')])
for b, d in zip(range(-90, 100, 10), range(760, 0, -40)):
	text(X0 + pct(spbc(b, d)) + 2, Y0 + PLOT*(d - 10)/DEPTH, 's m halo',
		('+%d' if b > 0 else '%d') % b)
data(["<path class='d2' d='{{spbc}}'/>", "<path class='d3' d='{{blows}}'/>",
	"<path class='d1' d='{{dsn}}'/>"])
text(X0, Y0 + PLOT + 49, None, "<tspan class='m'>Balance number (B): </tspan>{{b}}"
	"<tspan class='m' dx='16'>Area (A): </tspan>{{a}}")
text(X0, Y0 + PLOT + 64, None, '{{balance}}')
BALANCE = finish()

# The layer strength diagram, with the other properties under it.  The
# expected pavement is last in the legend, since it can be left out.
start('Layer strength diagram')
legend([('d3', 'Data', None), ('d4', 'User defined', None),
	('d1', 'Redefined', None), ('d2', '{{expname}}', '<g{{noexp}}>%s</g>')])
axis(True, [0.1, 1, 10, 100], lambda v: PLOT/3*(log10(v) + 1), 'DN (mm/blow)')
grid, grid2 = '', ''
for decade in range(3):
	for i in range(1 if decade > 0 else 2, 10):
		s = 'M%s,%sv%s' % (n(X0 + PLOT/3*(decade + log10(i))), n(Y0), n(PLOT))
		if i == 1:
			grid += s
		else:
			grid2 += s
frame(grid, grid2)
scale(Y0 + PLOT + 14, 'CBR (%)',
	[1000, 500, 200, 100, 50, 20, 10, 5, 3], dn_from_cbr)
scale(Y0 + PLOT + 54, 'UCS (kPa)',
	[20000, 10000, 5000, 2000, 1000, 500, 200, 100, 50], dn_from_ucs, True)
scale(Y0 + PLOT + 54, 'E-Mod (MPa)',
	[1500, 1000, 500, 200, 100, 50, 30], dn_from_emod)
data(["<path class='d2' d='{{expected}}'/>", "<path class='d3' d='{{dn}}'/>",
	"<path class='d4' d='{{def}}'/>", "<path class='d1' d='{{redef}}'/>"])
STRENGTH = finish()

# The report.
def field(label, value, wide=False):
	out.append('<div%s><dt>%s</dt><dd>%s</dd></div>'
		% ((" class='w'" if wide else ''), label, value))

def table(title, heads, rows, cls=None):
	out.append('<h2>%s</h2>' % title)
	out.append('<table%s><thead><tr>' % (" class='%s'" % cls if cls else ''))
	for name, units in heads:
		out.append('<th>%s<span>%s</span></th>' % (name, units or '&#160;'))
	out.append('</tr></thead><tbody>')
	out.append(rows)
	out.append('</tbody></table>')

HEADS = [
	('From&#8211;To', '(mm)'), ('Avg. DN', '(mm/blow)'),
	('Std. dev.', '(mm/blow)'), ('CBR', '(%)'), ('Range', '{{range}}'),
	('UCS', '(kPa)'), ('Range', '{{range}}'), ('E-Mod', '(MPa)'),
	('Range', '{{range}}'),
]
DESIGN_HEADS = [
	('From&#8211;To', '(mm)'), ('Avg. DN', '(mm/blow)'),
	('Required', '(mm/blow)'), ('Result', ''),
]

del out[:]
out.append('<!DOCTYPE html>')
out.append("<html lang='en'>")
out.append('<head>')
out.append("<meta charset='utf-8'>")
out.append("<meta name='viewport' content='width=device-width, initial-scale=1'>")
out.append('<title>DCP summary: {{road}} {{distance}} km {{position}}</title>')
out.append('<style>')
out.append(REPORT_STYLE + STYLE + '</style>')
out.append('</head>')
out.append('<body>')
out.append("<article class='dcp-report'>")
out.append('<h1>DCP summary</h1>')
out.append('<dl>')
field('Area', '{{area}}')
field('Road', '{{road}}')
field('Distance', '{{distance}} km')
field('Position', '{{position}}')
field('Test date', '{{date}}')
field('Moisture', '{{moisture}}')
field('Base type', '{{base}}')
field('Category', '{{category}}')
field('Structure number (DSN<sub>800</sub>)', '{{dsn800}}', True)
field('Structural capacity', '{{capacity}} million SAs', True)
out.append('</dl>')
out.append('<section>')
table('User defined layer summary', HEADS, '{{defined}}')
out.append('</section>')
out.append('<section>')
table('Redefined layer summary', HEADS, '{{redefined}}')
out.append('</section>')
# The check against the design catalogue is only shown when it is asked
# for.
out.append('<section{{nodesign}}>')
table('{{designtitle}}', DESIGN_HEADS, '{{design}}', 'design')
out.append('</section>')
out.append("<section class='plots'>")
out.append('{{balanceplot}}{{strengthplot}}')
out.append('</section>')
out.append('</article>')
out.append('</body>')
out.append('</html>')
REPORT = list(out)

# Some compilers limit the length of a string, so each template is
# written in pieces, which are only ever broken between lines.
END = ')svg"'

def write(f, name, lines):
	pieces = ['']
	for line in lines:
		if END in line:
			sys.exit('The template cannot contain ' + END)
		if len(pieces[-1]) + len(line) > 8000:
			pieces.append('')
		pieces[-1] += line + '\n'
	f.write('\nstatic const char * const %s[] = {\n' % name)
	for p in pieces:
		f.write('R"svg(' + p + END + ',\n')
	f.write('};\n')

with open(sys.argv[2], 'w', newline='\n') as f:
	f.write('// Made by dcpsvg.py, so do not edit this.\n\n')
	f.write('#define DCP_SVG_PLOT %s\n' % n(PLOT))
	write(f, 'DCP_SVG_STYLE', ['<style>', STYLE + '</style>'])
	write(f, 'DCP_SVG_BALANCE', BALANCE)
	write(f, 'DCP_SVG_STRENGTH', STRENGTH)
	write(f, 'DCP_HTML_REPORT', REPORT)
