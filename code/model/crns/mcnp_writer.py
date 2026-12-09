# -*- coding: utf-8 -*-
"""
Writer of MCNP inputs with safe formatting and checks ("lint").

Guarantees of the generated format:
  * lines of at most 80 columns (compatible with MCNP 6.1/6.2/6.3);
  * ASCII only (accents removed from the comments);
  * card continuation by 5 leading blanks;
  * exactly one blank line between cells / surfaces / data;
  * cross-checks: referenced surfaces and materials exist, tally cells
    exist, number of SD entries = number of cells, increasing energy bins,
    IMP defined in every cell.
"""
import re
import unicodedata

WIDTH = 80
INDENT = '     '


def pure_ascii(s):
    s = unicodedata.normalize('NFKD', str(s))
    s = s.encode('ascii', 'ignore').decode('ascii')
    return s.replace('\t', ' ')


def fnum(x, sig=7):
    """Number in a compact format accepted by MCNP."""
    if isinstance(x, str):
        return x
    if isinstance(x, bool):
        return '1' if x else '0'
    if isinstance(x, int):
        return str(x)
    if x == 0:
        return '0'
    if 1.0 <= abs(x) < 1e9 and abs(x - round(x)) < 1e-9 * abs(x):
        return str(int(round(x)))
    s = ('%.' + str(sig) + 'g') % x
    if 'e' in s:
        mant, ex = s.split('e')
        s = '%se%d' % (mant, int(ex))
    return s


def wrap(first, tokens, width=WIDTH - 2):
    """Builds a card: `first` (name) + tokens, wrapped into lines."""
    lines = []
    current = first
    for t in tokens:
        t = str(t)
        if len(current) + 1 + len(t) > width:
            lines.append(current)
            current = INDENT + t
        else:
            current = current + ' ' + t if current.strip() else INDENT + t
    lines.append(current)
    return lines


def comment(text, width=WIDTH - 2):
    text = pure_ascii(text)
    out = []
    for paragraph in text.split('\n'):
        words = paragraph.split()
        current = 'c'
        for p in words:
            if len(current) + 1 + len(p) > width:
                out.append(current)
                current = 'c   ' + p
            else:
                current += ' ' + p
        out.append(current)
    return out


class InputMCNP(object):
    def __init__(self, title):
        self.title = pure_ascii(title)[:WIDTH]
        self.cells = []        # list of lines
        self.surfaces = []
        self.data = []
        self._cells = {}           # num -> dict(mat, surfs, imp)
        self._surfaces = {}
        self._materials = set()
        self._tallies = {}       # num -> dict(kind, targets, sd, cf, e)
        self._tally_order = []

    # ------------------------------------------------------------------
    def comment_cells(self, txt):
        self.cells.extend(comment(txt))

    def comment_surfaces(self, txt):
        self.surfaces.extend(comment(txt))

    def comment_data(self, txt):
        self.data.extend(comment(txt))

    def cell(self, num, mat, dens, geom, params='IMP:N=1', note=None):
        if num in self._cells:
            raise ValueError('repeated cell: %s' % num)
        if mat == 0:
            header = ['%d' % num, '0']
        else:
            header = ['%d' % num, '%d' % mat, fnum(-abs(dens), 7)]
        toks = header + geom.split() + params.split()
        lines = wrap(toks[0], toks[1:])
        if note:
            n = ' $ ' + pure_ascii(note)
            if len(lines[-1]) + len(n) <= WIDTH:
                lines[-1] += n
        self.cells.extend(lines)
        surfs = [abs(int(t)) for t in re.findall(r'[-+]?\d+', geom.replace('#', ' '))]
        self._cells[num] = dict(mat=mat, surfs=surfs, imp=('IMP' in params.upper()))

    def surface(self, num, kind, params, reflecting=False, note=None):
        if num in self._surfaces:
            raise ValueError('repeated surface: %s' % num)
        name = ('*%d' % num) if reflecting else ('%d' % num)
        toks = [kind] + [fnum(p) for p in params]
        lines = wrap(name, toks)
        if note:
            n = ' $ ' + pure_ascii(note)
            if len(lines[-1]) + len(n) <= WIDTH:
                lines[-1] += n
        self.surfaces.extend(lines)
        self._surfaces[num] = kind

    def card(self, name, tokens=(), note=None):
        lines = wrap(name, [fnum(t) for t in tokens])
        if note:
            n = ' $ ' + pure_ascii(note)
            if len(lines[-1]) + len(n) <= WIDTH:
                lines[-1] += n
        self.data.extend(lines)

    def material(self, num, zaids_frac, mt=None, note=None, extras=None):
        """zaids_frac: list of (zaid, atom fraction > 0)."""
        if num in self._materials:
            raise ValueError('repeated material: %s' % num)
        if note:
            self.data.extend(comment(note))
        toks = []
        for z, f in zaids_frac:
            toks.append(z)
            toks.append('%.7e' % f)
        if extras:
            toks.extend(extras)
        # two pairs per line (readability)
        lines = []
        first = 'm%d' % num
        i = 0
        while i < len(toks):
            pair = toks[i:i + 4]
            if i == 0:
                lines.append(first + '  ' + '  '.join(pair))
            else:
                lines.append(INDENT + '  '.join(pair))
            i += 4
        for l in lines:
            if len(l) > WIDTH:
                raise ValueError('material line too long: %s' % l)
        self.data.extend(lines)
        self._materials.add(num)
        if mt:
            self.card('mt%d' % num, [mt])

    def tally(self, num, kind, particle, targets, e=None, sd=None, cf=None,
              fm=None, c=None, fc=None, extras=None):
        """kind: 1, 2 or 4 (the tally number must end with the kind)."""
        if num % 10 != kind:
            raise ValueError('tally %d does not end with %d' % (num, kind))
        if fc:
            self.card('fc%d' % num, [pure_ascii(fc)[:70]])
        self.card('f%d:%s' % (num, particle), [str(a) for a in targets])
        if e:
            self.card('e%d' % num, [fnum(x, 6) for x in e])
        if c:
            self.card('c%d' % num, [fnum(x, 6) for x in c])
        if sd is not None:
            self.card('sd%d' % num, [fnum(x, 7) for x in sd])
        if cf:
            self.card('cf%d' % num, [str(a) for a in cf])
        if fm:
            self.card('fm%d' % num, fm)
        for name, toks in (extras or []):
            self.card(name % num, toks)
        self._tallies[num] = dict(kind=kind, targets=list(targets), e=e, sd=sd, cf=cf)
        self._tally_order.append(num)

    # ------------------------------------------------------------------
    def text(self):
        parts = [self.title]
        parts += self.cells
        parts.append('')
        parts += self.surfaces
        parts.append('')
        parts += self.data
        parts.append('')
        return '\n'.join(parts) + '\n'

    def lint(self):
        """List of problems (empty = ok)."""
        prob = []
        txt = self.text()
        lines = txt.split('\n')
        for i, l in enumerate(lines, 1):
            if len(l) > WIDTH:
                prob.append('line %d with %d columns' % (i, len(l)))
            if '\t' in l:
                prob.append('line %d contains a TAB' % i)
            try:
                l.encode('ascii')
            except UnicodeEncodeError:
                prob.append('line %d is not ASCII' % i)
        # blocks: title + cells + '' + surfaces + '' + data + ''
        blanks = [i for i, l in enumerate(lines) if l.strip() == '']
        if len(blanks) < 3:
            prob.append('invalid block structure (blank lines)')
        else:
            # no blank line is allowed inside the blocks
            expected = {len(self.cells) + 1, len(self.cells) + len(self.surfaces) + 2}
            inner = [b for b in blanks if b < len(lines) - 2]
            if set(inner) != expected:
                prob.append('unexpected blank lines: %s' % inner)
        for n, c in self._cells.items():
            for s in c['surfs']:
                if s not in self._surfaces:
                    prob.append('cell %d uses undefined surface %d' % (n, s))
            if c['mat'] and c['mat'] not in self._materials:
                prob.append('cell %d uses undefined material %d' % (n, c['mat']))
            if not c['imp']:
                prob.append('cell %d without IMP' % n)
        # re-read the text: energy/cosine bins increasing AS WRITTEN
        cards, current = [], None
        for l in self.data:
            if l.startswith(INDENT) and current is not None:
                current[1].extend(l.split())
            elif not l.lower().startswith('c ') and l.strip():
                current = [l.split()[0].lower(), l.split()[1:]]
                cards.append(current)
            else:
                current = None
        for name, toks in cards:
            if re.match(r'^(e|c)\d+$', name):
                try:
                    v = [float(x) for x in toks if x.lower() not in ('t', 'nt', 'c')]
                except ValueError:
                    prob.append('card %s with a non-numeric value' % name)
                    continue
                if any(v[i + 1] <= v[i] for i in range(len(v) - 1)):
                    prob.append('card %s: written values are not increasing' % name)
        for n, t in self._tallies.items():
            for a in (t['targets'] if t['kind'] in (1, 2, 4) else []):
                a = int(str(a).strip('()'))
                if t['kind'] == 4 and a not in self._cells:
                    prob.append('tally %d: undefined cell %d' % (n, a))
                if t['kind'] in (1, 2) and a not in self._surfaces:
                    prob.append('tally %d: undefined surface %d' % (n, a))
            if t['sd'] is not None and len(t['sd']) != len(t['targets']):
                prob.append('tally %d: SD with %d entries for %d targets'
                            % (n, len(t['sd']), len(t['targets'])))
            if t['cf']:
                for a in t['cf']:
                    if int(a) not in self._cells:
                        prob.append('tally %d: CF cell %s undefined' % (n, a))
            if t['e']:
                e = list(t['e'])
                if any(e[i + 1] <= e[i] for i in range(len(e) - 1)):
                    prob.append('tally %d: energy bins are not increasing' % n)
        return prob
