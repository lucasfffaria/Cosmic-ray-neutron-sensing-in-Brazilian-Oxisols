# -*- coding: utf-8 -*-
"""
Reader of the MCTAL file (standard ASCII format of MCNP 5/6) and of the OUTP.

MCTAL: for each tally the dimensions are f (cells/surfaces), d (total /
direct or total / flagged), u (user), s (segment), m (multiplier),
c (cosine), e (energy), t (time); the values are listed with t varying
fastest. Lines "ut/st/mt/ct/et/tt" indicate a total bin at the end and
"uc..." cumulative bins. The listed bounds are the UPPER bounds of the bins.
"""
import os
import re

_NUM = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')


def _floats(s):
    out = []
    for t in s.split():
        try:
            out.append(float(t))
        except ValueError:
            # numbers stuck together, such as 1.0E-01-2.0E-02
            out.extend(float(x) for x in _NUM.findall(t))
    return out


class Tally(object):
    DIMS = ['f', 'd', 'u', 's', 'm', 'c', 'e', 't']

    def __init__(self, num):
        self.num = num
        self.particle = None
        self.kind = None
        self.comment = ''
        self.n = {k: 1 for k in self.DIMS}
        self.total = {k: False for k in self.DIMS}
        self.bins = {k: [] for k in self.DIMS}
        self.vals = []
        self.errs = []
        self.tfc = None          # (nps, mean, error, fom) of the last line
        self.inconsistent = False

    def index(self, **ix):
        i = 0
        for k in self.DIMS:
            v = ix.get(k, 0)
            n = self.n[k]
            if v < 0:
                v += n
            if not 0 <= v < n:
                raise IndexError('%s=%d outside [0,%d)' % (k, v, n))
            i = i * n + v
        return i

    def value(self, **ix):
        i = self.index(**ix)
        return self.vals[i], self.errs[i]

    def series(self, dim, **ix):
        """values along one dimension (e.g. energy)."""
        out = []
        for j in range(self.n[dim]):
            q = dict(ix)
            q[dim] = j
            out.append(self.value(**q))
        return out

    def n_real_bins(self, dim):
        """bins without the total."""
        return self.n[dim] - (1 if self.total[dim] else 0)


class Mctal(object):
    def __init__(self, path):
        self.path = path
        self.tallies = {}
        self.nps = None
        self.code = ''
        self.title = ''
        self._read(path)

    def __getitem__(self, num):
        return self.tallies[num]

    def __contains__(self, num):
        return num in self.tallies

    def _read(self, path):
        with open(path, 'r', errors='replace') as f:
            L = f.read().splitlines()
        header = L[0].split()
        self.code = ' '.join(header[:2])
        # last fields: knod nps rnr
        ints = []
        for t in header[::-1]:
            try:
                ints.append(int(t))
            except ValueError:
                break
        if len(ints) >= 2:
            self.nps = ints[1]
        self.title = L[1].strip() if len(L) > 1 else ''
        i = 2
        while i < len(L) and not L[i].startswith('tally'):
            i += 1
        while i < len(L):
            if not L[i].startswith('tally'):
                i += 1
                continue
            i = self._read_tally(L, i)

    def _read_tally(self, L, i):
        p = L[i].split()
        t = Tally(int(p[1]))
        try:
            ipt = int(p[2])
            t.kind = int(p[3]) if len(p) > 3 else None
        except ValueError:
            ipt = 0
        i += 1
        if ipt < 0:          # particle list
            i += 1
        # comment(s) up to the "f" line
        comments = []
        while i < len(L) and not re.match(r'^f\s+\d', L[i]):
            comments.append(L[i].strip())
            i += 1
        t.comment = ' '.join(c for c in comments if c)
        for dim in Tally.DIMS:
            m = re.match(r'^([a-z])([tc]?)\s+(\d+)', L[i])
            if not m or m.group(1) != dim:
                raise ValueError('MCTAL: expected "%s" at line %d: %r' % (dim, i + 1, L[i]))
            n = int(m.group(3))
            flag = m.group(2)
            t.n[dim] = max(1, n)
            t.total[dim] = (flag == 't')
            i += 1
            # list (bounds/cells): following lines that start with a blank
            entries = []
            while i < len(L) and L[i][:1] in (' ', '\t') and L[i].strip():
                entries.extend(L[i].split() if dim == 'f' else _floats(L[i]))
                i += 1
            t.bins[dim] = entries
        if not L[i].startswith('vals'):
            raise ValueError('MCTAL: expected "vals" at line %d' % (i + 1))
        i += 1
        nums = []
        while i < len(L) and not L[i].startswith('tfc'):
            nums.extend(_floats(L[i]))
            i += 1
        t.vals = nums[0::2]
        t.errs = nums[1::2]
        total = 1
        for k in Tally.DIMS:
            total *= t.n[k]
        t.inconsistent = (len(t.vals) != total)
        if t.inconsistent:
            t.comment += ' [MCTAL: %d values, expected %d]' % (len(t.vals), total)
        if i < len(L) and L[i].startswith('tfc'):
            n_lines = int(L[i].split()[1])
            i += 1
            last = None
            for _ in range(n_lines):
                if i < len(L) and not L[i].startswith('tally'):
                    last = _floats(L[i])
                    i += 1
            if last and len(last) >= 4:
                t.tfc = tuple(last[:4])
        self.tallies[t.num] = t
        return i


# ---------------------------------------------------------------------------
# OUTP
# ---------------------------------------------------------------------------
def read_outp(path):
    """Useful information of the MCNP output file."""
    info = {'fatal': [], 'warnings': [], 'ctm_min': None, 'nps': None,
            'finished': False, 'reason': '', 'version': '', 'lost': 0,
            'checks': {}, 'xs_used': [], 'full_fatal_messages': []}
    if not path or not os.path.exists(path):
        return info
    with open(path, 'r', errors='replace') as f:
        L = f.read().splitlines()
    seen = set()
    current_tally = None
    for k, l in enumerate(L):
        s = l.strip()
        low = s.lower()
        if not info['version'] and ('code name & version' in low or low.startswith('mcnp')):
            info['version'] = s[:80]
        if 'physics models disabled' in low:
            info['models'] = 'disabled'
        elif 'physics models enabled' in low:
            info['models'] = 'enabled'
        # table 101: "always use model above" of the neutron (1e36 = models disabled)
        m = re.match(r'^\s*\d+\s+n\s+neutron\s+(.*)$', l)
        if m:
            nums = _floats(m.group(1))
            if len(nums) >= 6:
                info['model_above_mev'] = nums[5]
                info['models'] = 'enabled' if nums[5] < 1e30 else 'disabled'
        if 'fatal error' in low:
            msg = s
            if k + 1 < len(L) and L[k + 1].strip() and 'fatal' not in L[k + 1].lower():
                msg += ' | ' + L[k + 1].strip()
            if msg not in seen:
                seen.add(msg)
                info['fatal'].append(msg)
        elif low.startswith('warning.'):
            if s not in seen and len(info['warnings']) < 200:
                seen.add(s)
                info['warnings'].append(s)
        m = re.search(r'computer time\s*=\s*([\d.Ee+-]+)\s*minutes', s)
        if m:
            info['ctm_min'] = float(m.group(1))
        m = re.search(r'run terminated (?:when|because)\s*(.*)', s)
        if m:
            info['finished'] = True
            info['reason'] = s
            m2 = re.search(r'when\s+(\d+)\s+particle histories', s)
            if m2:
                info['nps'] = int(m2.group(1))
        m = re.search(r'dump no\.\s*\d+.*nps\s*=\s*(\d+).*ctm\s*=\s*([\d.]+)', s)
        if m:
            info['nps'] = int(m.group(1))
            info['ctm_dump_min'] = float(m.group(2))
        m = re.search(r'(\d+)\s+particles? got lost', low)
        if m:
            info['lost'] = max(info['lost'], int(m.group(1)))
        if 'results of 10 statistical checks' in low:
            m3 = re.search(r'tally\s+(\d+)', low)
            current_tally = int(m3.group(1)) if m3 else None
        elif low.startswith('passed?') and current_tally is not None:
            toks = low.split()[1:]
            info['checks'][current_tally] = sum(1 for x in toks if x == 'yes')
            current_tally = None
    return info
