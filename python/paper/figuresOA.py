r""" Figure builders for the supplemental appendix: the calibrations across rho, the baseline path of the endogenous design
(escPathPaper, US_ESC_Path), the tax against a pinned design (escTauTheta), each under either cost (`k`, the `_linear`
twin at k = 1). House style from figures.py (_panel, SERIES, INK); drawn at the measure (5.91 in). The print twins of the
site's interactive figures (`<explorer>_print`, the last section) are drawn at a page's text width instead (PRINTWIDTH).

Each writes results/paper/Figs/<name>.{pdf,png,svg} and <name>.marks.json through figures._save. Every data
point is its own artist, tagged with figures.markId; the text of its mark is the value as the tables print it
(tablesOA's formatters), with tex escapes removed. Lines are drawn untagged beneath the points.
"""
import os
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

import config as C
import datasets as D
import tablesOA as T
from tablesUS import COUNTRYNAME
from figures import SERIES, INK, _panel, _save, markId, signed, plain
from figuresUS import _barPanel, _dumbbellPanel, RHOCOLOURS, ZEROROW, THETAZERO
from tables import BANNER

MARKERS = ('o', 's', '^')
SURFACE = '#fcfcfb'
WIDTH = 5.91                       # \linewidth of the paper, in inches


def _plain(text):
    """ A tex cell as a mark's text: escapes and math shifts removed ('15.06\\%' -> '15.06%'). """
    return text.replace('\\%', '%').replace('$', '')


def _point(ax, x, y, gid, colour, marker = 'o', ms = 3.6, z = 4):
    """ One tagged data mark, a Line2D of its own so that the svg carries its id exactly once. """
    (pt,) = ax.plot([x], [y], linestyle = 'none', marker = marker, markersize = ms, color = colour,
                    markeredgecolor = SURFACE, markeredgewidth = 0.5, zorder = z)
    pt.set_gid(gid)
    return pt


def _mark(gid, label, series, panel, value, text):
    return {'id': gid, 'label': label, 'series': series, 'panel': panel, 'value': float(value),
            'text': text, 'table': None, 'row': None}


def _style(ax, title, ylabel = '', xlabel = None):
    _panel(ax, title, ylabel, titlesize = 8.5, labelsize = 7)
    ax.yaxis.label.set_fontsize(7.5)
    if xlabel:
        ax.set_xlabel(xlabel, color = INK['secondary'], fontsize = 7.5)


def _key(handles, labels, ax, **kw):
    leg = ax.legend(handles, labels, frameon = False, fontsize = 7, labelcolor = INK['secondary'], **kw)
    return leg


# ---------------------------------------------------------------------------------------------------
# The calibrations across rho
# ---------------------------------------------------------------------------------------------------
def _rhoPanel(ax, xs, ys, gids, colour, marker, highlight = None):
    """ A line through (xs, ys), untagged, and one tagged point per value. `highlight`: the x drawn in ink
    (the paper's rho). """
    ax.plot(xs, ys, color = colour, linewidth = 1.2, zorder = 3)
    for x, y, gid in zip(xs, ys, gids):
        ink = highlight is not None and np.isclose(x, highlight)
        _point(ax, x, y, gid, INK['primary'] if ink else colour, marker, ms = 4.2 if ink else 3.4,
               z = 5 if ink else 4)


ARGPANELS = [('β',  r'Discount factor $\beta$',             'Discount factor β',             '',               1.),
             ('ω',  r'Political weight of the old $\omega$', 'Political weight of the old ω', '',               1.),
             ('sr', 'Savings rate, % of GDP',               'Savings rate {year}, % of GDP', '',               100.),
             ('ι',  r'Informal savings ratio $\iota$',       'Informal savings ratio ι',      '',               1.),
             ('η0', r'Productivity $\eta_0$',                'Informal productivity η0',      '',               1.),
             ('X0', r'Taste for leisure $X_0$',              'Informal taste for leisure X0', '',               1.)]
ARGASCII = {'β': 'beta', 'ω': 'omega', 'sr': 'sr', 'ι': 'iota', 'η0': 'eta0', 'X0': 'X0'}    # mark-id parts


def argRhoGrid(commonX = None):
    r""" The Argentine calibration across the rho grid (results/calibration/informalSavings_rhoGrid*): beta,
    omega, the savings rate and the informal savings ratio of the calibration year, eta_0 and X_0, one panel
    each against rho, the paper's rho in ink. The common X is not drawn: the vector-X sweep does not record
    it. """
    commonX = C.ARG['commonX'] if commonX is None else commonX
    sfx = C.variantSuffix(commonX, 'ARG')
    name = 'ARG_RhoGrid' + sfx
    g = T.argRhoGrid(commonX)
    fmt = {c: f for c, _, f in T.ARGRHOCOLS}
    year = C.calendar()['year0']
    ρ1 = C.ARG['ρBaseline']
    fig, axes = plt.subplots(2, 3, figsize = (WIDTH, 3.9), constrained_layout = True, sharex = True)
    marks = []
    for k, (ax, (col, title, plainTitle, ylabel, scale)) in enumerate(zip(axes.ravel(), ARGPANELS)):
        _style(ax, title.format(year = year), ylabel, '$\\rho$' if k >= 3 else None)
        xs, ys = g['ρ'].values.astype(float), scale*g[col].values.astype(float)
        gids = [markId(name, ARGASCII[col], 'rho' + C.num(x, 1)) for x in xs]
        _rhoPanel(ax, xs, ys, gids, SERIES[0], 'o', highlight = ρ1)
        for x, v, gid in zip(xs, g[col].values.astype(float), gids):
            marks.append(_mark(gid, 'ρ = ' + C.num(x, 1), '', plainTitle.format(year = year), scale*v,
                               _plain(fmt[col](v))))
    dot = lambda c, ms: Line2D([], [], linestyle = 'none', marker = 'o', markersize = ms, color = c,
                               markeredgecolor = SURFACE, markeredgewidth = 0.5)
    fig.legend([dot(SERIES[0], 3.4), dot(INK['primary'], 4.2)],
               ['calibration at each $\\rho$', '$\\rho = ' + C.num(ρ1, 0) + '$, the paper\'s specification'],
               loc = 'outside lower center', ncol = 2, frameon = False, fontsize = 7, labelcolor = INK['secondary'])
    return _save(fig, name, marks)


OECDPANELS = [('β',  r'Discount factor $\beta$ (all three)', 'Discount factor β',            '',               1.),
              ('ω',  r'Political weight of the old $\omega$', 'Political weight of the old ω', '',               1.),
              ('X',  r'Taste for leisure $X$',               'Taste for leisure X',           '',               1.),
              ('R',  r'Interest factor $R$, 30 years',       'Interest factor R, 30 years',   '',               1.),
              ('sr', 'Savings rate, % of GDP',               'Savings rate {year}, % of GDP', '',               100.)]
ASCII = {'β': 'beta', 'ω': 'omega', 'X': 'X', 'R': 'R', 'sr': 'sr'}


def oecdRhoGrid(commonX = None):
    r""" The U.S., UK and French calibrations across the rho grid (results/calibration/{US,UK,FR}_rhoGrid*):
    beta (calibrated for the U.S. and imposed on the other two, so drawn once), omega, the common X, the
    30-year interest factor R and the savings rate of the calibration year, one panel each against rho, a
    series per country, the paper's rho in ink. Under vector X the sweeps record no X and its panel is left
    out. """
    commonX = C.US['commonX'] if commonX is None else commonX
    sfx = C.variantSuffix(commonX)
    name = 'OECD_RhoGrid' + sfx
    sw = T.oecdSweeps(commonX)
    fmt = {c: f for c, _, f in T.OECDRHOCOLS}
    year = C.usCalendar()['year0']
    ρ1 = C.US['ρBaseline']
    panels = [p for p in OECDPANELS if commonX or p[0] != 'X']
    fig, axes = plt.subplots(2, 3, figsize = (WIDTH, 4.1), constrained_layout = True, sharex = True)
    slots = axes.ravel()
    marks = []
    colours = dict(zip([c for c, _ in T.OECDHOSTS], (SERIES[0], SERIES[1], INK['secondary'])))
    markers = dict(zip([c for c, _ in T.OECDHOSTS], MARKERS))
    for k, (ax, (col, title, plainTitle, ylabel, scale)) in enumerate(zip(slots, panels)):
        # an axis gets the rho label where no panel sits below it
        below = k >= 3 or k + 3 >= len(panels)
        _style(ax, title.format(year = year), ylabel, '$\\rho$' if below else None)
        ax.tick_params(labelbottom = below)
        hosts = T.OECDHOSTS[:1] if col == 'β' else T.OECDHOSTS
        for c, key in hosts:
            g = sw[c]
            xs, vs = g['ρ'].values.astype(float), g[col].values.astype(float)
            gids = [markId(name, ASCII[col], key, 'rho' + C.num(x, 1)) for x in xs]
            _rhoPanel(ax, xs, scale*vs, gids, colours[c], markers[c], highlight = ρ1)
            for x, v, gid in zip(xs, vs, gids):
                marks.append(_mark(gid, 'ρ = ' + C.num(x, 1), COUNTRYNAME[c], plainTitle.format(year = year),
                                   scale*v, _plain(fmt[col](v))))
    for ax in slots[len(panels):]:
        ax.axis('off')
    handles = [Line2D([], [], color = colours[c], marker = markers[c], markersize = 3.4, linewidth = 1.2,
                      markeredgecolor = SURFACE, markeredgewidth = 0.5) for c, _ in T.OECDHOSTS]
    handles.append(Line2D([], [], linestyle = 'none', marker = 'o', markersize = 4.2, color = INK['primary'],
                          markeredgecolor = SURFACE, markeredgewidth = 0.5))
    _key(handles, [COUNTRYNAME[c] for c, _ in T.OECDHOSTS] + ['$\\rho = ' + C.num(ρ1, 0) + '$, the paper\'s'],
         slots[len(panels)], loc = 'center')
    return _save(fig, name, marks)


# ---------------------------------------------------------------------------------------------------
# The 2020 tax against inherited savings
# ---------------------------------------------------------------------------------------------------
def usTaxState():
    r""" US_TaxState: the U.S. tax policy of 2020 against the savings the 2020 economy inherits, as a multiple of
    their equilibrium value, one line per rho of the paper (datasets.taxPolicyState; design given, each rho at
    its own calibration). The equilibrium point, where every line passes through the calibrated tax, is the
    vertical rule. Colours as the supplemental appendix's rho series. """
    name = 'US_TaxState'
    df = D.taxPolicyState()
    year0 = C.usCalendar()['year0']
    colours = {0.5: SERIES[0], 1.0: SERIES[1], 2.0: INK['secondary']}
    fig, ax = plt.subplots(1, 1, figsize = (WIDTH*0.62, 2.5), constrained_layout = True)
    _style(ax, '', 'Tax rate in {}, percent'.format(year0),
           'Savings inherited in {}, relative to the equilibrium path'.format(year0))
    ax.axvline(1., color = INK['secondary'], linewidth = 0.6, linestyle = (0, (2, 2)), zorder = 1)
    marks, handles, labels = [], [], []
    for k, ρ in enumerate(sorted(df['ρ'].unique())):
        if float(ρ) not in colours:
            raise ValueError('US_TaxState: no colour for ρ = {}'.format(ρ))
        sub = df[np.isclose(df['ρ'], ρ) & np.isfinite(df['τ2020'])]
        xs, ys = sub['s_2019/s*'].values.astype(float), 100*sub['τ2020'].values.astype(float)
        colour = colours[float(ρ)]
        ax.plot(xs, ys, color = colour, linewidth = 1.2, zorder = 3)
        for x, y in zip(xs, ys):
            gid = markId(name, 'rho' + C.num(ρ, 1), 's' + C.num(x, 2))
            _point(ax, x, y, gid, colour, MARKERS[k], ms = 3.2)
            marks.append(_mark(gid, 'inherited savings × ' + C.num(x, 2), 'ρ = ' + C.num(ρ, 1),
                               'Tax rate in {}'.format(year0), y, C.num(y, 2) + '%'))
        handles.append(Line2D([], [], color = colour, marker = MARKERS[k], markersize = 3.2, linewidth = 1.2,
                              markeredgecolor = SURFACE, markeredgewidth = 0.5))
        labels.append(r'$\rho = ' + C.num(ρ, 1) + '$' + (' (log)' if np.isclose(ρ, 1.0) else ''))
    _key(handles, labels, ax, loc = 'upper right')
    return _save(fig, name, marks)


# ---------------------------------------------------------------------------------------------------
# The endogenous design's baseline path
# ---------------------------------------------------------------------------------------------------
def escPathPaper(k = 2):
    r""" The U.S. baseline path with the design chosen (page C1), at the baseline rho (log preferences) and from the
    calibration year on, where the calibration pins the design and everything after is the model's: workers per
    retiree, the design chosen against theta* pinned, and the tax rate with the design chosen and with it pinned
    (datasets.escPath), under the cost with tau^k (datasets.escDir; US_ESC_Path + config.costSuffix(k)). The path from
    1990, the other rhos and the Frisch elasticities are the datasets' (siteData.escPaths). """
    name = 'US_ESC_Path' + C.costSuffix(k)
    ρ1, spec = C.US['ρBaseline'], C.US['esc']['spec']
    year0 = C.usCalendar()['year0']
    df = D.escPath(ρ1, k = k)
    df = df[df['date'].astype(int) >= year0].reset_index(drop = True)
    θstar = float(D.escCalibration(k = k)[(ρ1, spec)]['θStar'])
    xs = df['date'].values.astype(int)
    chosen, pinned = SERIES[0], SERIES[1]
    dashed = (0, (4, 2))
    fig, axes = plt.subplots(1, 3, figsize = (WIDTH, 2.3), constrained_layout = True)
    panels = [('nu', r'Workers per retiree $\nu_t$', 'Workers per retiree ν_t', ''),
              ('theta', r'Pension design $\theta_t$', 'Pension design θ_t', ''),
              ('tau', r'Tax rate $\tau_t$', 'Tax rate τ_t', 'percent')]
    marks = []
    for ax, (pid, title, plainTitle, ylabel) in zip(axes, panels):
        _style(ax, title, ylabel, 'year')
        # a tick per period, labelled every other one: six four-digit years do not fit a third of the measure
        ax.set_xticks(xs)
        ax.set_xticklabels([str(x) if k % 2 == 0 else '' for k, x in enumerate(xs)])
        if pid == 'nu':
            series = [('ν', INK['secondary'], '', 'o', 'solid', 1., lambda r, v: C.num(v, 2))]
        elif pid == 'theta':
            ax.axhline(θstar, color = pinned, linewidth = 1.2, linestyle = dashed, zorder = 2)
            series = [('θ', chosen, 'chosen', 'o', 'solid', 1., lambda r, v: _plain(T.escPathCells(r)[0]))]
        else:
            series = [('τExo', pinned, 'pinned', 's', dashed, 100., lambda r, v: _plain(T.escPathCells(r)[2])),
                      ('τ', chosen, 'chosen', 'o', 'solid', 100., lambda r, v: _plain(T.escPathCells(r)[1]))]
        for col, colour, label, marker, ls, scale, text in series:
            vs = scale*df[col].values.astype(float)
            ax.plot(xs, vs, color = colour, linewidth = 1.2, linestyle = ls, zorder = 3)
            for (_, r), x, v in zip(df.iterrows(), xs, vs):
                gid = markId(name, pid, label or 'data', x)
                _point(ax, x, v, gid, colour, marker)
                marks.append(_mark(gid, str(x), label, plainTitle, v, text(r, v / scale)))
    # room under the pinned line, and its label above it at the right, where the chosen path has left it
    lo, hi = axes[1].get_ylim()
    axes[1].set_ylim(min(lo, θstar - 0.012), hi)
    axes[1].annotate(r'pinned, $\theta^{\ast} = ' + C.num(θstar, 3) + '$', xy = (1., θstar),
                     xycoords = ('axes fraction', 'data'), xytext = (-2, 2), textcoords = 'offset points',
                     ha = 'right', va = 'bottom', fontsize = 7, color = INK['secondary'])
    handles = [Line2D([], [], color = chosen, marker = 'o', markersize = 3.6, linewidth = 1.2,
                      markeredgecolor = SURFACE, markeredgewidth = 0.5),
               Line2D([], [], color = pinned, marker = 's', markersize = 3.6, linewidth = 1.2, linestyle = dashed,
                      markeredgecolor = SURFACE, markeredgewidth = 0.5)]
    leg = axes[2].legend(handles, [r'$\theta$ chosen', r'$\theta$ pinned at $\theta^{\ast}$'], loc = 'lower right',
                         fontsize = 7, labelcolor = INK['secondary'], frameon = False)
    leg.set_zorder(6)
    return _save(fig, name, marks)


# ---------------------------------------------------------------------------------------------------
# The tax against a pinned design
# ---------------------------------------------------------------------------------------------------
def tauThetaPeaks(d):
    """ For one frame of datasets.escTauTheta: (θ at the largest τ, that τ, τ at θ = 0, τ at θ = 1, whether τ falls
    at every step), τ in percent. """
    τ = 100*d['τ'].values.astype(float)
    k = int(np.argmax(τ))
    return float(d['θpin'].iloc[k]), float(τ[k]), float(τ[0]), float(τ[-1]), bool(np.all(np.diff(τ) < 0))


def escTauTheta(k = 2):
    r""" US_ESC_TauTheta: the U.S. tax rate of 2020 against a design pinned on the whole path (datasets.escTauTheta,
    python/US/runTauTheta.py), without the cost (section 6's calibration) and under the cost with tau^k at its calibrated
    λ (datasets.escDir; US_ESC_TauTheta + config.costSuffix(k)), each economy calibrated at the observed θ* (vertical
    rule); every point is a pinned design (the grid, θ*, and the steps around the costly economy's peak). Also writes
    `<name>_note.tex`: the peak and the corners of both curves. """
    name = 'US_ESC_TauTheta' + C.costSuffix(k)
    spec = C.US['esc']['spec']
    tt = D.escTauTheta(k = k)
    year0 = C.usCalendar()['year0']
    θstar = float(C.theta0())
    fig, ax = plt.subplots(1, 1, figsize = (WIDTH*0.62, 2.6), constrained_layout = True)
    _style(ax, '', 'Tax rate in {}, percent'.format(year0), r'Pension design $\theta$, pinned at every date')
    ax.axvline(θstar, color = INK['secondary'], linewidth = 0.6, linestyle = (0, (2, 2)), zorder = 1)
    marks, handles, labels = [], [], []
    series = (('none', SERIES[0], 'o', 'without the cost'), (spec, SERIES[1], 's', 'with the cost'))
    for which, colour, marker, label in series:
        d = tt[which]
        xs, ys = d['θpin'].values.astype(float), 100*d['τ'].values.astype(float)
        ax.plot(xs, ys, color = colour, linewidth = 1.2, zorder = 3)
        for x, y, kind in zip(xs, ys, d['kind']):
            gid = markId(name, which, 'theta' + '{:.4f}'.format(x))
            _point(ax, x, y, gid, colour, marker, ms = 3.2 if kind == 'grid' else 2.0)
            marks.append(_mark(gid, 'θ = {:.3f}'.format(x), label, 'Tax rate in {}'.format(year0), y,
                               C.num(y, 2) + '%'))
        handles.append(Line2D([], [], color = colour, marker = marker, markersize = 3.2, linewidth = 1.2,
                              markeredgecolor = SURFACE, markeredgewidth = 0.5))
        labels.append(label)
    handles.append(Line2D([], [], color = INK['secondary'], linewidth = 0.6, linestyle = (0, (2, 2))))
    labels.append(r'observed $\theta^{\ast}$')
    _key(handles, labels, ax, loc = 'upper right')
    out = _save(fig, name, marks)
    θ0n, peak0, lo0, hi0, falls0 = tauThetaPeaks(tt['none'])
    θ1, peak1, lo1, hi1, falls1 = tauThetaPeaks(tt[spec])
    lam = float(tt[spec]['p'].iloc[0])
    pc = lambda v: C.num(v, 2) + r'\%'
    first = ((r'Without the cost the tax rate falls with the design, from ' + pc(lo0) + r' at $\theta = 0$ to '
              + pc(hi0) + r' at $\theta = 1$ (' + C.pp((hi0 - lo0)/100) + ').') if falls0 else
             (r'Without the cost the tax rate is ' + pc(lo0) + r' at $\theta = 0$, peaks at ' + pc(peak0)
              + r' at $\theta = ' + C.num(θ0n, 2) + '$ and is ' + pc(hi0) + r' at $\theta = 1$.'))
    second = (r' With the cost it is ' + pc(lo1) + r' at $\theta = 0$, peaks at ' + pc(peak1) + r' at $\theta = '
              + C.num(θ1, 2) + '$, against ' + pc(100*float(tt[spec].loc[np.isclose(tt[spec]['θpin'], θstar), 'τ'].iloc[0]))
              + r' at $\theta^{\ast}$, and falls to ' + pc(hi1) + r' at $\theta = 1$.')
    step = tt[spec].loc[tt[spec]['kind'] == 'refine', 'θpin']
    grid = C.US['tauTheta']['grid']                              # the note names it as the first, second and last point
    if not np.allclose(np.diff(grid), grid[1] - grid[0]):
        raise ValueError("config.US['tauTheta']['grid'] is not equally spaced: {}".format(grid))
    note = (r'\textit{Note:} The U.S.\ in ' + str(year0) + r' under log preferences ($\rho = 1$), with the design '
            r'pinned at the same $\theta$ at every date and the economy started from its own steady state; $\beta$, '
            r'$\omega$ and $X$ stay at their calibration at the observed $\theta^{\ast} = ' + C.num(θstar, 3)
            + r'$ (dashed line), without the cost as in section \ref{sec:oecd} and with ' + C.COSTWORDS[k]
            + r' of equation \eqref{' + C.COSTEQ[k] + r'} at $\lambda = ' + C.num(lam, 2) + '$'
            + (r' (table \ref{table:US_ESC:calibration})' if k == C.US['esc']['tauPower'] else '') + '. ' + first + second
            + (r' The designs are $\theta = {:g}, {:g}, \dots, {:g}$, $\theta^{{\ast}}$ and, around the peak, steps of '.format(
                   grid[0], grid[1], grid[-1])
               + C.num(float(np.diff(np.sort(step.values)).min()), 2) + '.' if len(step) > 1 else ''))
    path = os.path.join(C.PAPERDIR, 'Figs', name + '_note.tex')
    with open(path, 'w', encoding = 'utf-8', newline = '\n') as f:
        f.write(BANNER.format(name = name, src = 'results/' + os.path.basename(D.escDir(k)) + '/escTauTheta.csv, '
                              'escCalibration.csv') + note + '\n')
    return out + [path]


# ---------------------------------------------------------------------------------------------------
# Page D1's section on inequality: the Gini against the model's measures
# ---------------------------------------------------------------------------------------------------
# Label offsets in points, with a cost (pixels^2) that keeps the far ones for when every near one collides.
OFFSETS = [(3, 2, 'left', 'bottom', 0), (3, -2, 'left', 'top', 0), (-3, 2, 'right', 'bottom', 0),
           (-3, -2, 'right', 'top', 0), (0, 4, 'center', 'bottom', 0), (0, -4, 'center', 'top', 0),
           (5, 0, 'left', 'center', 0), (-5, 0, 'right', 'center', 0), (7, 5, 'left', 'bottom', 25),
           (-7, -5, 'right', 'top', 25), (7, -5, 'left', 'top', 25), (-7, 5, 'right', 'bottom', 25),
           (0, 8, 'center', 'bottom', 25), (0, -8, 'center', 'top', 25)]


def _isoLabels(ax, xs, ys, texts, bold = (), avoid = (), fontsize = 5.6, ambiguous = 40., passes = 3):
    """ Point labels at the first of OFFSETS with no overlap, else the least bad: the score is the offset's cost plus
    the overlap (pixels^2) with placed labels (x4), other markers and the boxes `avoid`, plus `ambiguous` (x10 at a far
    offset) where another marker is nearer the label than its own, plus 1e5 outside the axes. Crowded points first,
    then `passes` passes that re-place each label against all the others. Needs the final layout. """
    from matplotlib.transforms import Bbox
    fig = ax.figure
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    pts = ax.transData.transform(np.c_[xs, ys])
    rad = 2.2*fig.dpi/72
    dots = [Bbox.from_extents(px - rad, py - rad, px + rad, py + rad) for px, py in pts]
    box = ax.get_window_extent(rend)
    ov = lambda a, b: max(0., min(a.x1, b.x1) - max(a.x0, b.x0))*max(0., min(a.y1, b.y1) - max(a.y0, b.y0))
    dist = lambda b, p: np.hypot(max(b.x0 - p[0], 0, p[0] - b.x1), max(b.y0 - p[1], 0, p[1] - b.y1))

    def score(i, bb, others, far):
        s = 4*sum(ov(bb, q) for q in others) + sum(ov(bb, d) for j, d in enumerate(dots) if j != i)
        s += sum(ov(bb, a) for a in avoid)
        own = dist(bb, pts[i])
        s += ambiguous*(10 if far else 1)*any(dist(bb, pts[j]) < own for j in range(len(pts)) if j != i)
        if not (box.x0 <= bb.x0 and bb.x1 <= box.x1 and box.y0 <= bb.y0 and bb.y1 <= box.y1):
            s += 1e5
        return s

    def place(i, others):
        best = None
        for dx, dy, ha, va, cost in OFFSETS:
            t = ax.annotate(texts[i], (xs[i], ys[i]), xytext = (dx, dy), textcoords = 'offset points', ha = ha,
                            va = va, fontsize = fontsize, zorder = 6,
                            color = INK['primary'] if texts[i] in bold else INK['secondary'],
                            fontweight = 'bold' if texts[i] in bold else 'normal')
            bb = t.get_window_extent(rend).expanded(1.04, 1.08)
            s = cost + score(i, bb, others, cost > 0)
            if best is None or s < best[0]:
                if best is not None:
                    best[1].remove()
                best = (s, t, bb)
            else:
                t.remove()
            if s == 0:
                break
        return best

    crowd = [-sum(ov(dots[i].expanded(4, 4), d) > 0 for d in dots) for i in range(len(xs))]
    placed = {}
    for i in np.argsort(crowd, kind = 'stable'):
        placed[i] = place(i, [b for _, _, b in placed.values()])
    for _ in range(passes):
        for i in list(placed):
            placed[i][1].remove()
            placed[i] = place(i, [b for j, (_, _, b) in placed.items() if j != i])


def oecdInequalityMeasures():
    r""" OECD_InequalityMeasures (page D1): on the countries of figure 1 (tablesOA.inequalityMeasures), the Gini of
    disposable income against the two measures of the income groups the model is fed (tablesOA.INEQUALITYMEASURES:
    y_3/y_1 and Ṽ), one panel each, with the least-squares line over all of them and over all but the U.S., and Pearson's
    r and Spearman's rank correlation with and without the U.S. Writes results/paper/oecdInequalityCorrelations.csv
    (tablesOA.inequalityCorrelations, which OECD_InequalityCorrelations prints) and its note. Every dot and line is a
    mark, a dot linked to its country's row of OECD_Countries, a line and the statistics to their row of
    OECD_InequalityCorrelations. """
    import oecdFigure1 as F1
    from figuresOECD26 import EDGE, yearsText, INEQUALITYSOURCE
    name = 'OECD_InequalityMeasures'
    m = T.inequalityMeasures()
    corr = T.inequalityCorrelations(m)
    os.makedirs(C.PAPERDIR, exist_ok = True)
    csv = D.paperCsv(D.OECDINEQCORR)
    corr.to_csv(csv, index = False)
    cols = T.INEQUALITYMEASURES
    H = 2.75*len(cols) + 0.7
    fig, axes = plt.subplots(len(cols), 1, figsize = (WIDTH, H), sharex = True, squeeze = False)
    # a fixed layout: constrained_layout counts the source lines and collapses the axes
    fig.subplots_adjust(left = 0.09, right = 0.985, top = 1 - 0.35/H, bottom = 0.75/H, hspace = 0.42)
    x = m['gini'].astype(float)
    lo, hi = float(x.min()), float(x.max())
    pad = 0.06*(hi - lo)
    G = C.INEQUALITYLABELS['gini']
    marks, statBox = [], {}
    for k, (ax, col) in enumerate(zip(axes[:, 0], cols)):
        lab = C.INEQUALITYLABELS[col]
        panel = '{} against {}'.format(lab['plain'], G['plain'])
        c = corr[(corr['measure'] == col) & (corr['sample'] == 'all')].iloc[0]
        cn = corr[(corr['measure'] == col) & (corr['sample'] == 'noUSA')].iloc[0]
        _panel(ax, '', '', labelsize = 6.5)
        ax.set_ylabel(lab['axis'].split(', ')[-1], color = INK['secondary'], fontsize = 7.5)
        # the title's second line is blank: the source line is drawn into it in secondary ink
        ax.set_title('({}) {}\n'.format('abc'[k], lab['axis']), color = INK['primary'], fontsize = 8, loc = 'left',
                     pad = 3)
        ax.text(0, 1.0, INEQUALITYSOURCE[col] + ', ' + yearsText(m['year']), transform = ax.transAxes, ha = 'left',
                va = 'bottom', fontsize = 6.3, color = INK['secondary'])
        ax.tick_params(labelbottom = True, length = 2.5)
        y = m[col].astype(float)
        for iso in m.index:
            pt, = ax.plot(x[iso], y[iso], 'o', ms = 3.8, ls = 'none', zorder = 4 if iso == 'USA' else 3,
                          color = SERIES[0], mec = EDGE, mew = 0.5)
            pt.set_gid(markId(name, col, iso.lower()))
            marks.append({'id': pt.get_gid(), 'label': m.at[iso, 'country'], 'series': 'data', 'panel': panel,
                          'value': float(y[iso]),
                          'text': '{}: {}; {}: {}'.format(G['mark'], G['fmt'].format(x[iso]), lab['mark'],
                                                          lab['fmt'].format(y[iso])),
                          'table': 'OECD_Countries', 'row': iso.lower()})
        nu = np.asarray(m.index != 'USA')
        for o, keep, style, part in ((c, np.ones(len(m), bool), {'color': SERIES[0], 'lw': 1.1}, 'all'),
                                     (cn, nu, {'color': INK['muted'], 'lw': 0.9, 'ls': (0, (3, 2))}, 'nousa')):
            xs = np.array([float(x[keep].min()), float(x[keep].max())])
            ln, = ax.plot(xs, o['intercept'] + o['slope']*xs, zorder = 2, **style)
            ln.set_gid(markId(name, col, 'fit', part))
            marks.append({'id': ln.get_gid(), 'series': 'data', 'panel': panel, 'value': float(o['slope']),
                          'label': 'least squares, ' + ('all' if part == 'all' else 'without the U.S.'),
                          'text': 'slope {} (s.e. {})'.format(lab['fmt'].format(o['slope']), lab['fmt'].format(o['se'])),
                          'table': 'OECD_InequalityCorrelations', 'row': T._keyOf(col) + '_' + part})
        # headroom: the statistics box spans the top left of the axes, so every point under it (left 70% of the
        # axis) stays in the lower 70% of the axis, room for a label above it
        ymin, ymax = float(y.min()), float(y.max())
        bottom = ymin - 0.08*(ymax - ymin)
        yLeft = float(y[x <= lo - pad + 0.70*(hi - lo + 2*pad)].max())
        ax.set_ylim(bottom, max(ymax + 0.10*(ymax - ymin), (yLeft - 0.30*bottom)/0.70))
        ax.set_xlim(lo - pad, hi + pad)
        statBox[ax] = ax.text(0.03, 0.97, 'r = {:.2f}   (without the U.S. {:.2f})\nSpearman {:.2f}   ({:.2f}),  n = {}'.format(
            c['pearson'], cn['pearson'], c['spearman'], cn['spearman'], int(c['n'])), transform = ax.transAxes,
            ha = 'left', va = 'top', fontsize = 6.2, color = INK['secondary'], linespacing = 1.35, zorder = 7,
            bbox = {'facecolor': EDGE, 'edgecolor': 'none', 'alpha': 0.9, 'pad': 1.5})
        statBox[ax].set_gid(markId(name, col, 'stats'))
        marks.append({'id': statBox[ax].get_gid(), 'label': 'Pearson r', 'series': 'data', 'panel': panel,
                      'value': float(c['pearson']),
                      'text': 'r {:.2f}, without the U.S. {:.2f}; Spearman {:.2f}, without the U.S. {:.2f}'.format(
                          c['pearson'], cn['pearson'], c['spearman'], cn['spearman']),
                      'table': 'OECD_InequalityCorrelations', 'row': T._keyOf(col) + '_all'})
    axes[-1, 0].set_xlabel('{} (WIID, {})'.format(F1.LABEL['gini'], yearsText(m['gini_year'])),
                           color = INK['secondary'], fontsize = 7.5)
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    for ax, col in zip(axes[:, 0], cols):
        _isoLabels(ax, x.to_numpy(float), m[col].to_numpy(float), list(m.index), bold = ('USA',),
                   avoid = [statBox[ax].get_window_extent(rend).expanded(1.06, 1.25)])
    h = [Line2D([], [], color = SERIES[0], lw = 1.1), Line2D([], [], color = INK['muted'], lw = 0.9, ls = (0, (3, 2)))]
    fig.legend(h, ['least squares, all {}'.format(len(m)), 'least squares, without the U.S.'],
               loc = 'lower center', ncol = 2, frameon = False, fontsize = 6.5, labelcolor = INK['secondary'],
               handlelength = 1.8, columnspacing = 1.4)
    out = _save(fig, name, marks)
    g = D.incomeGroups(m.index)
    shares = ', '.join(r'{:.0f}\%'.format(100*float(g['gamma{}'.format(k)].iloc[0])) for k in (1, 2, 3))
    note = (r'\textit{Note:} The ' + str(len(m)) + r' countries of figure \ref{fig:US:OECDdata}. The Gini is that of '
            r'disposable income (WIID); high over low income, $y_3/y_1$, and the dispersion $\tilde V = \sum_i \gamma_i '
            r'(y_i - 1)^2/y_i$ are of the three income groups the model is fed, at the U.S.\ shares of the population ('
            + shares + r', from the bottom), in the gross earnings of men working full time (OECD). The solid line is '
            r'the least-squares fit over all countries, the dashed one over all but the U.S.; each panel gives '
            r'Pearson\textquotesingle s $r$ and Spearman\textquotesingle s rank correlation, with the U.S.\ and, in '
            r'parentheses, without it (table \ref{table:OA:OECD_InequalityCorrelations}).')
    path = os.path.join(C.PAPERDIR, 'Figs', name + '_note.tex')
    with open(path, 'w', encoding = 'utf-8', newline = '\n') as f:
        f.write(BANNER.format(name = name, src = 'data/oecdFigure1.csv, oecd29_distribution.csv, oecd26_theta.csv')
                + note + '\n')
    return out + [csv, path]


# ---------------------------------------------------------------------------------------------------
# The print twins of the site's interactive figures
# ---------------------------------------------------------------------------------------------------
# One static figure per explorer of writing/OnlineAppendix (assets/oa.js and the pages' OJS cells), read off the dataset
# the explorer reads (results/paper/Data, siteData.py) with the filters of its cell, so that the explorer's opening view
# is one panel or one row of the figure, with the same numbers. A control becomes: an outcome or variable selector a
# column per value; a choice of specification (rho or xi, common or vector X, the cost on the design, the country, the
# cost parameter) a row per value; section 7's cost of redistribution a figure per cost (PRINTCOST); the rho slider of
# ARG_ReformPaths the lines of C.ARG['ρTable']; the design chosen and pinned both in a panel, chosen solid, pinned dashed
# with open markers. A series value the dataset holds for no scenario of a row is not drawn (the cost on the design is
# calibrated at rho = 1 only), nor a scenario it holds at no value (across xi only acute ageing is run); a hole inside
# what is left raises MissingInput, and no value is zero-filled. Every point's mark carries `data`, the dataset row it
# shows (test_onlineAppendix.test_print_figures_are_the_datasets). Each figure writes <name>_note.tex.
PRINTWIDTH = 6.25                  # the text width of an A4 or letter page at 1 in margins, in inches
PT = 8.                            # the smallest type at the printed size: these figures are drawn at that size
PRINTCOST = {1: '_linear', 2: '_quadratic'}          # each cost's figure, printed side by side as (a) and (b)
DASH = (0, (4, 2))
# How a mark prints a value, as the explorers do (oa.js OUTCOMES): a level, or a change in CHANGEUNIT.
LEVELTEXT = {'tau': '{:.2f}%', 'sr': '{:.2f}%', 'workweek': '{:.2f} hours', 'theta': '{:.3f}', 'nu': '{:.3f}',
             'iota': '{:.3f}'}
CHANGEUNIT = {'tau': 'p.p.', 'sr': 'p.p.', 'workweek': 'hours'}
# The two-scenario rows of section 6's chart: what a mark adds to the row's label (oa.js counterfactuals' tooltips).
SCENARIONOTE = {'theta0': ' (θ = 0)', 'theta1': ' (θ = 1)', 'acute': ' (acute)', 'mild': ' (mild)'}
# oa.js ROWS_GIVEN, the rows of OECD_LeisureRows and ROWS_CHOSEN: (label, dataset scenarios, figuresUS._barPanel's kind)
GIVENROWS = [('Pension design', ('theta0', 'theta1'), 'tone'), ('Ageing', ('acute', 'mild'), 'line'),
             ('French income distr.', ('income',), None), ('French voting', ('voting',), None),
             ('French leisure', ('leisure',), None)]
LEISUREROWS = [('French income distr.', ('income',), None), ('French leisure', ('leisure',), None),
               ('All French characteristics', ('frall',), None)]
CHOSENROWS = [('Acute ageing', ('acute',), None), ('French income distr.', ('income',), None),
              ('French voting', ('voting',), None), ('French leisure', ('leisure',), None)]
# oa.js GIVEN_OUTCOMES and CHOSEN_OUTCOMES: (outcome, column title, axis)
GIVENOUTCOMES = [('tau', 'Tax rate', 'change, p.p.'), ('sr', 'Savings over GDP', 'change, p.p. of GDP'),
                 ('workweek', 'Workweek', 'change, hours')]
CHOSENOUTCOMES = [('theta', r'Pension design $\theta$', 'level in 2020')] + GIVENOUTCOMES
# The path explorers' panels: workers per retiree, then each variable of PATHVARS (esc-paths.qmd), and oa.js ARGPANELS.
PATHCOLUMNS = [('nu', 'Workers per\nretiree ' + r'$\nu$'), ('theta', 'Pension\ndesign ' + r'$\theta$'),
               ('tau', 'Tax rate\n' + r'$\tau$, %'), ('sr', 'Savings over\nGDP, %'), ('workweek', 'Workweek,\nhours')]
ARGPRINT = [('tau', r'Tax rate $\tau$ (%)'), ('sr', 'Savings over GDP (%)'), ('workweek', 'Average workweek (hours)'),
            ('iota', r'Informal savings ratio $\iota$')]
COUNTRYPRINT = {'US': ('U.S.', SERIES[0], 'o'), 'UK': ('UK', SERIES[1], 's'), 'FR': ('France', INK['secondary'], '^')}


def _siteData(name):
    """ A dataset of the site's interactive figures as build.py wrote it, results/paper/Data/<name>.csv. """
    p = os.path.join(C.PAPERDIR, 'Data', name + '.csv')
    if not os.path.exists(p):
        raise D.MissingInput(p)
    return pd.read_csv(p)


def _at(df, **where):
    """ The rows of `df` at `where`; a float compares as oa.js's near (within 1e-9). """
    keep = np.ones(len(df), bool)
    for col, v in where.items():
        keep &= (np.abs(df[col].values.astype(float) - v) < 1e-9) if isinstance(v, float) else (df[col].values == v)
    return df[keep]


def _one(df, **where):
    """ The one row at `where`, or None where the dataset does not hold it; two rows raise (#8). """
    r = _at(df, **where)
    if len(r) > 1:
        raise ValueError('{} rows at {}'.format(len(r), where))
    return None if r.empty else r.iloc[0]


def _dataMark(gid, label, series, panel, value, text, csv, where, column):
    """ A mark that names the dataset row it shows: `where` selects one row of results/paper/Data/<csv>.csv and
    `column` holds the value. """
    m = _mark(gid, label, series, panel, value, text)
    m['data'] = {'csv': csv, 'column': column,
                 'where': {c: v if isinstance(v, str) else int(v) if isinstance(v, (int, np.integer)) else float(v)
                           for c, v in where.items()}}
    return m


def _text(outcome, v, change):
    return signed(v, 2, CHANGEUNIT[outcome]) if change else LEVELTEXT[outcome].format(v)


def _series(field, values, paper):
    """ A colour dimension of the explorers (oa.js RHO, XI): its values in the paper's three colours by position, as
    oa.js seriesColours, the paper's value named. """
    sym = {'rho': r'\rho', 'xi': r'\xi'}[field]
    return {'field': field, 'values': [float(v) for v in values], 'paper': float(paper),
            'labels': ['$' + sym + ' = {:g}$'.format(v) + (', the paper\'s' if np.isclose(v, paper) else '')
                       for v in values],
            'colours': RHOCOLOURS[:len(values)]}


def _xiSeries(df):
    """ The Frisch elasticities of a dataset's 'xi' block, the workbook's (that of its 'main' rows) the paper's. """
    main = df.loc[df['source'] == 'main', 'xi'].unique()
    if len(main) != 1:
        raise ValueError('more than one ξ in the main rows: {}'.format(sorted(main)))
    return _series('xi', sorted(df.loc[df['source'] == 'xi', 'xi'].unique()), main[0])


def _keep(s, values):
    """ The series `s` restricted to `values`, each keeping its colour. """
    idx = [s['values'].index(v) for v in values]
    return dict(s, values = list(values), labels = [s['labels'][i] for i in idx], colours = [s['colours'][i] for i in idx])


def _complete(df, scenarios, s, outcomes, readings = (None,)):
    """ The scenario rows and series values of one grid row that `df` holds: a value held for no scenario is not drawn,
    nor a scenario held at no value; a hole inside what is left raises MissingInput (a bar or a dumbbell missing from
    its group would read as a zero). `scenarios`: [(label, dataset scenarios, kind)]. """
    f = s['field']

    def held(keys, v):
        return all(_one(df, scenario = sc, outcome = o, **{f: v}, **({} if rd is None else {'reading': rd})) is not None
                   for sc in keys for o in outcomes for rd in readings)
    have = {(j, v): held(keys, v) for j, (_, keys, _) in enumerate(scenarios) for v in s['values']}
    vs = [v for v in s['values'] if any(have[j, v] for j in range(len(scenarios)))]
    js = [j for j in range(len(scenarios)) if any(have[j, v] for v in vs)]
    holes = ['{} at {} = {:g}'.format(scenarios[j][0], f, v) for j in js for v in vs if not have[j, v]]
    if holes:
        raise D.MissingInput(holes)
    return [scenarios[j] for j in js], _keep(s, vs)


def _printGrid(heights, ncols, extra, wspace = 0.03):
    """ A figure at PRINTWIDTH whose grid rows have the plot heights `heights`, with `extra` inches for the titles,
    the axes and the key (constrained layout). """
    fig = plt.figure(figsize = (PRINTWIDTH, sum(heights) + extra), layout = 'constrained')
    fig.get_layout_engine().set(w_pad = 0.03, h_pad = 0.03, wspace = wspace, hspace = 0.04)
    return fig, fig.add_gridspec(len(heights), ncols, height_ratios = heights)


def _printType(ax):
    """ A panel's type at PT: figuresUS's panels set theirs for a figure drawn wider than the page. figures._panel's
    title is the left one. """
    ax.set_title(ax.get_title('left'), loc = 'left', fontsize = PT + 0.5, color = INK['primary'], pad = 4)
    ax.xaxis.label.set_fontsize(PT)
    ax.tick_params(labelsize = PT, length = 2.5, pad = 2)
    for t in ax.texts:
        t.set_fontsize(PT)


def _heading(ax, text):
    """ A grid row's heading, the specification it holds: the y label of its first column. """
    ax.set_ylabel(text, fontsize = PT + 0.5, color = INK['primary'], fontweight = 'bold', labelpad = 5)


def _printKey(fig, entries, ncol):
    """ One key under the grid; entries [(handle, label)]. """
    fig.legend([h for h, _ in entries], [l for _, l in entries], loc = 'outside lower center', ncol = ncol,
               frameon = False, fontsize = PT, labelcolor = INK['secondary'], handlelength = 2.2, columnspacing = 1.2)


def _seriesKey(sets, handle, extra = ()):
    """ The key entries of the series of a figure's rows (one set per field, the fullest of a field's) and the key's
    column count, matplotlib filling a key by columns: one set on one line and `extra` on a second, two sets on two lines
    and `extra` in a column after them. """
    full = {}
    for s in sets:
        if len(s['values']) > len(full.get(s['field'], {'values': ()})['values']):
            full[s['field']] = s
    sets = list(full.values())
    per = [[(handle(c, np.isclose(v, s['paper'])), l) for v, c, l in zip(s['values'], s['colours'], s['labels'])]
           for s in sets]
    if len(per) == 1 and not extra:
        return per[0], len(per[0])
    if len(per) == 1:
        blank = (Line2D([], [], linestyle = 'none'), '')
        n = max(len(per[0]), len(extra))
        lines = [per[0] + [blank]*(n - len(per[0])), list(extra) + [blank]*(n - len(extra))]
        return [e for col in zip(*lines) for e in col], n
    return [e for col in zip(*per) for e in col] + list(extra), len(per[0]) + (len(extra) + 1)//2


def _readingHandles(dumbbell = False):
    """ The key's entries for the two readings of the design, in ink. """
    if dumbbell:
        return [(Line2D([], [], marker = 'o', linestyle = 'none', markerfacecolor = 'white', markersize = 5,
                        markeredgecolor = INK['primary']), r'$\theta$ pinned at the observed design'),
                (Line2D([], [], marker = 'o', linestyle = 'none', markerfacecolor = INK['primary'], markersize = 5,
                        markeredgecolor = 'white'), r'$\theta$ chosen by the electorate')]
    return [(Line2D([], [], color = INK['primary'], linewidth = 1.2, marker = 'o', markersize = 3.4,
                    markeredgecolor = SURFACE, markeredgewidth = 0.5), 'design chosen'),
            (Line2D([], [], color = INK['primary'], linewidth = 1.2, linestyle = DASH, marker = 'o', markersize = 3.4,
                    markerfacecolor = 'white', markeredgewidth = 0.9), 'design pinned at the observed value')]


def _printPanel(ax, r, c, nRows, nCols, heading, shareX, nScen):
    """ A counterfactual panel of a print grid: the type at PT, three or four x ticks (a column of four is an inch
    wide), the row's heading on its first column, the first scenario on top (once per row, whose panels share the y
    axis), the inner columns' scenario labels hidden, and a shared column's x tick labels on the last row only. """
    _printType(ax)
    ax.xaxis.set_major_locator(MaxNLocator(nbins = 4 if nCols <= 3 else 3))
    if c == 0:
        _heading(ax, heading)
        ax.set_ylim(nScen - 0.5, -0.5)
    else:
        ax.tick_params(axis = 'y', labelleft = False)
    if shareX and r < nRows - 1:
        ax.tick_params(axis = 'x', labelbottom = False)
        ax.set_xlabel('')


def _scenarioHeight(nScen, nSeries):
    return max(0.5, nScen*(0.1 + 0.085*nSeries))


def _printNote(name, csv, text):
    """ <name>_note.tex beside the figure: its note, for the print edition. """
    path = os.path.join(C.PAPERDIR, 'Figs', name + '_note.tex')
    with open(path, 'w', encoding = 'utf-8', newline = '\n') as f:
        f.write(BANNER.format(name = name, src = 'results/paper/Data/' + csv + '.csv') + r'\textit{Note:} ' + text + '\n')
    return path


def _counterfactualGrid(name, csv, data, grid, scenarios, outcomes, shareX, chosen):
    r""" The site's counterfactual chart (oa.js counterfactuals) in print: a row per entry of `grid`, (key, heading,
    the explorer's filter, series), a column per outcome. mode 'given' (`chosen` False): figuresUS._barPanel's bars of
    the change against the baseline of the same calibration and series value, the design row in two tones and ageing a
    bar and a tick; mode 'chosen': _dumbbellPanel's dumbbells from the design pinned (open) to the design chosen
    (filled), the design a level beside the observed one (oa.js usObserved) and the corners, the rest the change against
    the baseline of the same reading. `shareX`: the rows share each column's axis (the explorer stacks them on one).
    Returns the figure and its marks. """
    outs = [o for o, _, _ in outcomes]
    readings = ('pinned', 'chosen') if chosen else (None,)
    rows = []
    for key, heading, where, s in grid:
        df = _at(data, **where)
        sc, s = _complete(df, scenarios, s, outs, readings)
        rows.append((key, heading, where, df, sc, s))
    observed = float(_at(data, host = 'US', outcome = 'theta', reading = 'pinned')['baseline'].iloc[0]) if chosen else None
    heights = [_scenarioHeight(len(sc), len(s['values'])) for *_, sc, s in rows]
    fig, gs = _printGrid(heights, len(outcomes), 0.62 + 0.36*(1 if shareX else len(rows)))
    marks, top = [], {}
    for r, (key, heading, where, df, sc, s) in enumerate(rows):
        labels, kinds, row0 = [lab for lab, _, _ in sc], [kind for _, _, kind in sc], None
        for c, (o, title, axis) in enumerate(outcomes):
            ax = fig.add_subplot(gs[r, c], sharey = row0, sharex = top.get(c) if shareX else None)
            top.setdefault(c, ax)
            row0 = row0 or ax
            level = chosen and o == 'theta'
            col = 'level' if level else 'change'
            series, gids = [], []
            for v, lab in zip(s['values'], s['labels']):
                vals, ids = [], []
                for label, keys, _ in sc:
                    xs, gs_ = [], []
                    for scen in keys:
                        for reading in readings:
                            at = dict(where, scenario = scen, outcome = o, **{s['field']: v},
                                      **({} if reading is None else {'reading': reading}))
                            x = float(_one(df, **at)[col])
                            gid = markId(name, key, o, scen, s['field'] + '{:.1f}'.format(v),
                                         *(() if reading is None else (reading,)))
                            marks.append(_dataMark(gid, label + (SCENARIONOTE[scen] if len(keys) > 1 else ''),
                                                   plain(lab) + ('' if reading is None else ', θ ' + reading),
                                                   plain(title), x, _text(o, x, not level), csv, at, col))
                            xs.append(x)
                            gs_.append(gid)
                    vals.append(tuple(xs) if len(xs) > 1 else xs[0])
                    ids.append(tuple(gs_) if len(gs_) > 1 else gs_[0])
                series.append((lab, vals))
                gids.append(ids)
            if chosen:
                _dumbbellPanel(ax, title if r == 0 else '', axis, labels, series, s['colours'],
                               ref = observed if level else 0., extraRefs = (0., 1.) if level else (), gids = gids,
                               zero = THETAZERO if level else ZEROROW)
                for coll in ax.collections:
                    coll.set_sizes([24.])
            else:
                _barPanel(ax, title if r == 0 else '', axis, labels, series, s['colours'], gids, kinds)
            _printPanel(ax, r, c, len(rows), len(outcomes), heading, shareX, len(labels))
            if level:
                ax.set_xlim(-0.04, 1.06)
                ax.set_xticks([0., 0.5, 1.])
    if chosen:
        entries, ncol = _seriesKey([s for *_, s in rows], lambda c, paper: Line2D([], [], color = c, linewidth = 1.8),
                                   _readingHandles(dumbbell = True))
    else:
        entries, ncol = _seriesKey([s for *_, s in rows], lambda c, paper: Patch(facecolor = c, edgecolor = 'none'))
    _printKey(fig, entries, ncol)
    return fig, marks


def oecdFrischPrint():
    r""" OECD_Frisch_print: the explorer of page B2 (OECD_Frisch) in print, from OECD_Counterfactuals.csv. Section 6's
    counterfactuals on the U.S. under the common X, the full effect, in 2020: across rho at the workbook xi (the top row,
    the explorer's opening view in its tax-rate panel) and across xi under log preferences (the bottom row), a column
    per outcome, the rows of figure 6.1 (GIVENROWS). """
    name, csv = 'OECD_Frisch_print', 'OECD_Counterfactuals'
    data = _siteData(csv)
    base = {'host': 'US', 'calibration': 'commonX', 'effect': 'full'}
    rho, xi = _series('rho', C.US['ρTable'], C.US['ρBaseline']), _xiSeries(data)
    grid = [('rho', r'Across $\rho$, $\xi = {:g}$'.format(xi['paper']), dict(base, source = 'main'), rho),
            ('xi', r'Across $\xi$, $\rho = {:g}$'.format(rho['paper']), dict(base, source = 'xi'), xi)]
    fig, marks = _counterfactualGrid(name, csv, data, grid, GIVENROWS, GIVENOUTCOMES, False, False)
    out = _save(fig, name, marks)
    note = (r'Each bar is the change against the U.S.\ baseline at the same $\rho$ and $\xi$, in '
            + str(C.usCalendar()['year0']) + r': across the intertemporal elasticity $\rho$ at the paper\textquotesingle s '
            r'Frisch elasticity $\xi = ' + '{:g}'.format(xi['paper']) + r'$ (top row), and across $\xi$ under log '
            r'preferences, $\rho = 1$ (bottom row), the U.S.\ and France recalibrated at each value, the targets '
            r'unchanged. In the design row the full color is $\theta = 0$ and the light tone $\theta = 1$; in the ageing '
            r'row the bar is acute ageing and the line across it mild ageing. France\textquotesingle s income groups are '
            r'cut at the U.S.\ income percentiles. Log preferences at $\rho = 1$, CRRA otherwise.')
    return out + [_printNote(name, csv, note)]


def oecdLeisureRowsPrint():
    r""" OECD_LeisureRows_print: the explorer of page B3 (OECD_LeisureRows) in print, from OECD_Counterfactuals.csv. The
    counterfactuals on the U.S. that the treatment of the taste for leisure moves (LEISUREROWS), the full effect, at each
    rho: under the common X (the top row, the explorer's opening view in its tax-rate panel) and the vector X_i (the
    bottom row), the rows sharing each column's axis as the explorer's facets share one, a column per outcome. """
    name, csv = 'OECD_LeisureRows_print', 'OECD_Counterfactuals'
    data = _siteData(csv)
    base = {'source': 'main', 'effect': 'full', 'host': 'US'}
    rho = _series('rho', C.US['ρTable'], C.US['ρBaseline'])
    grid = [('commonX', 'Common $X$,\nthe paper\'s', dict(base, calibration = 'commonX'), rho),
            ('vectorX', 'Vector $X_i$', dict(base, calibration = 'vectorX'), rho)]
    fig, marks = _counterfactualGrid(name, csv, data, grid, LEISUREROWS, GIVENOUTCOMES, True, False)
    out = _save(fig, name, marks)
    note = (r'France\textquotesingle s income distribution and leisure preferences imposed on the U.S.\ under the common '
            r'$X$, the paper\textquotesingle s (top row), and under the vector $X_i$ (bottom row), each the change '
            r'against the baseline of the same calibration and $\rho$, in ' + str(C.usCalendar()['year0']) + r'; the two '
            r'rows share each column\textquotesingle s axis. The design, ageing and voting rows are the same under the '
            r'two. All French characteristics imposes France\textquotesingle s income distribution, leisure preferences '
            r'and voting patterns at once.')
    return out + [_printNote(name, csv, note)]


def _costHeading(k):
    w = C.COSTWORDS[k]
    return w[0].upper() + w[1:]


DUMBBELLNOTE = (r'An open marker is the reading with the design pinned at the observed value, a filled one the reading '
                r'with the design chosen; the design is a level, the other outcomes the change against the baseline of '
                r'the same reading and {par}, in {year}. In the design panels the dark line is the observed design and '
                r'the light ones the corners $\theta = 0$ and $\theta = 1$.')


def escCostsPrint(k = 1):
    r""" ESC_Costs_print_<cost>: the explorer of page C2 (ESC_Costs) in print under the cost with tau^k (eq:esc:budget at
    k = 1, eq:esc:fk at k = 2; PRINTCOST), from ESC_Counterfactuals.csv. Section 7's counterfactuals on the U.S. under
    that cost at each rho (the top row; at k = 1 the explorer's opening view in its design panel) and under the cost on
    the design, calibrated at rho = 1 only (the bottom row), the rows sharing each column's axis, a column per outcome. """
    name, csv = 'ESC_Costs_print' + PRINTCOST[k], 'ESC_Counterfactuals'
    data = _siteData(csv)
    base = {'source': 'main', 'host': 'US', 'cost': C.COSTKEYS[k]}
    rho = _series('rho', C.US['ρTable'], C.US['ρBaseline'])
    grid = [(C.US['esc']['spec'], _costHeading(k).replace(' cost', '\ncost'), dict(base, spec = C.US['esc']['spec']), rho),
            (C.US['esc']['comparisonSpec'], 'A cost on\nthe design', dict(base, spec = C.US['esc']['comparisonSpec']), rho)]
    fig, marks = _counterfactualGrid(name, csv, data, grid, CHOSENROWS, CHOSENOUTCOMES, True, True)
    out = _save(fig, name, marks)
    note = (r'The U.S.\ under ' + C.COSTWORDS[k] + r' of equation \eqref{' + C.COSTEQ[k] + r'}, calibrated at each '
            r'$\rho$ (top row), and under a cost on the design, $f(\theta) = \phi + (1-\phi)\theta^{p}$, calibrated under '
            r'log preferences ($\rho = 1$) only (bottom row); the two rows share each column\textquotesingle s axis. '
            + DUMBBELLNOTE.format(par = r'$\rho$', year = C.usCalendar()['year0']))
    return out + [_printNote(name, csv, note)]


def escFrischPrint(k = 1):
    r""" ESC_Frisch_print_<cost>: the explorer of page C3 (ESC_Frisch) in print under the cost with tau^k (eq:esc:budget
    at k = 1, eq:esc:fk at k = 2), from ESC_Counterfactuals.csv. Section 7's counterfactuals on the U.S. across rho at the
    workbook xi (the top row; at k = 1 the explorer's opening view in its design panel) and across xi under log
    preferences, where acute ageing alone is run (the bottom row), each value recalibrated with its own cost parameter,
    a column per outcome. """
    name, csv = 'ESC_Frisch_print' + PRINTCOST[k], 'ESC_Counterfactuals'
    data = _siteData(csv)
    base = {'host': 'US', 'spec': C.US['esc']['spec'], 'cost': C.COSTKEYS[k]}
    rho, xi = _series('rho', C.US['ρTable'], C.US['ρBaseline']), _xiSeries(data)
    grid = [('rho', r'Across $\rho$, $\xi = {:g}$'.format(xi['paper']), dict(base, source = 'main'), rho),
            ('xi', 'Across $\\xi$,\n$\\rho = {:g}$'.format(rho['paper']), dict(base, source = 'xi'), xi)]
    fig, marks = _counterfactualGrid(name, csv, data, grid, CHOSENROWS, CHOSENOUTCOMES, False, True)
    out = _save(fig, name, marks)
    note = (r'The U.S.\ under ' + C.COSTWORDS[k] + r' of equation \eqref{' + C.COSTEQ[k] + r'}, recalibrated at each '
            r'value, the cost parameter included: across the intertemporal elasticity $\rho$ at the '
            r'paper\textquotesingle s Frisch elasticity $\xi = ' + '{:g}'.format(xi['paper']) + r'$ (top row), and across '
            r'$\xi$ under log preferences, $\rho = 1$ (bottom row), where only acute ageing is computed. '
            + DUMBBELLNOTE.format(par = 'elasticity', year = C.usCalendar()['year0']))
    return out + [_printNote(name, csv, note)]


def _records(df, where, variable, column):
    """ [(year, value, where, column)] of one line of a path panel: the rows of `df` at `where` and `variable`, by
    year; `where` grows the variable and the year, so that it selects the one row of the dataset each value is. """
    sub = _at(df, variable = variable, **where).sort_values('year')
    if sub['year'].duplicated().any():
        raise ValueError('two rows of one year at {}, {}'.format(where, variable))
    return [(int(r['year']), float(r[column]), dict(where, variable = variable, year = int(r['year'])), column)
            for _, r in sub.iterrows()]


def _pathLine(ax, name, parts, recs, colour, marker, dashed, lw, csv, series, panel, variable, marks):
    """ One line of a path panel (oa.js pathPanel): a point per record, a non-finite value left out (the explorer
    drops it too); dashed with open markers, or solid with filled ones. """
    pts = [p for p in recs if np.isfinite(p[1])]
    ax.plot([p[0] for p in pts], [p[1] for p in pts], color = colour, linewidth = lw,
            linestyle = DASH if dashed else 'solid', zorder = 3 + 0.1*lw)
    for year, v, where, col in pts:
        gid = markId(name, *parts, year)
        (pt,) = ax.plot([year], [v], linestyle = 'none', marker = marker, markersize = 3.4, color = colour,
                        markerfacecolor = 'white' if dashed else colour,
                        markeredgecolor = colour if dashed else SURFACE, markeredgewidth = 0.9 if dashed else 0.5,
                        zorder = 4 + 0.1*lw)
        pt.set_gid(gid)
        marks.append(_dataMark(gid, str(year), series, panel, v, LEVELTEXT[variable].format(v), csv, where, col))


def _yearAxis(ax, years, rule):
    """ A tick per period, labelled every other one where more than four share a narrow panel; the calibration or
    reform year dotted. """
    ax.set_xticks(years)
    ax.set_xticklabels([str(y) if len(years) <= 4 or i % 2 == 0 else '' for i, y in enumerate(years)])
    ax.axvline(rule, color = INK['secondary'], linewidth = 0.6, linestyle = (0, (2, 2)), zorder = 1)
    ax.yaxis.set_major_locator(MaxNLocator(nbins = 4))


def _pathGrid(name, csv, rows, lines, years, rule, entries, ncol, rowHeight = 1.12):
    """ The site's path grid (oa.js pathGrid) in print: a row per entry of `rows`, (key, heading), a column per entry
    of PATHCOLUMNS, workers per retiree first; lines(key, variable) gives a panel's lines as dicts (parts, records,
    colour, marker, dashed, lw, series), an entry with 'observed' an open circle per record instead. The rows share
    each column's years; each panel has its own y axis, as each view of the explorer has. Returns the figure's files. """
    fig, gs = _printGrid([rowHeight]*len(rows), len(PATHCOLUMNS), 0.95, wspace = 0.06)
    marks, top = [], {}
    for r, (key, heading) in enumerate(rows):
        for c, (variable, title) in enumerate(PATHCOLUMNS):
            ax = fig.add_subplot(gs[r, c], sharex = top.get(c))
            top.setdefault(c, ax)
            _panel(ax, title if r == 0 else '', '', titlesize = PT + 0.5, labelsize = PT)
            ax.tick_params(length = 2.5, pad = 2)
            panel = plain(title.replace(r'\nu', 'ν'))
            for ln in lines(key, variable):
                if ln.get('observed'):
                    for year, v, where, col in ln['records']:
                        (pt,) = ax.plot([year], [v], linestyle = 'none', marker = 'o', markersize = 6.5,
                                        markerfacecolor = 'none', markeredgecolor = ln['colour'], markeredgewidth = 1.0,
                                        zorder = 5)
                        pt.set_gid(markId(name, *ln['parts'], year))
                        marks.append(_dataMark(pt.get_gid(), str(year), ln['series'], panel, v,
                                               LEVELTEXT[variable].format(v), csv, where, col))
                    continue
                _pathLine(ax, name, ln['parts'], ln['records'], ln['colour'], ln['marker'], ln['dashed'], ln['lw'], csv,
                          ln['series'], panel, variable, marks)
            _yearAxis(ax, years, rule)
            if c == 0:
                _heading(ax, heading)
            if r < len(rows) - 1:
                ax.tick_params(axis = 'x', labelbottom = False)
    _printKey(fig, entries, ncol)
    return _save(fig, name, marks)


def argReformPathsPrint():
    r""" ARG_ReformPaths_print: the explorer of page A2 (ARG_ReformPaths, oa.js reformPaths) in print, from
    ARG_ReformPaths.csv. A panel per variable, the pre-reform path dashed with open markers and the reform path solid,
    at each rho of C.ARG['ρTable'] of the slider's grid in the paper's three colours, rho = 1 (the explorer's opening
    view) drawn heavier. """
    name, csv = 'ARG_ReformPaths_print', 'ARG_ReformPaths'
    df = _siteData(csv)
    s = _series('rho', C.ARG['ρTable'], C.ARG['ρBaseline'])
    years = sorted(int(y) for y in df['year'].unique())
    fig, axes = plt.subplots(2, 2, figsize = (PRINTWIDTH, 4.4), layout = 'constrained', sharex = True)
    fig.get_layout_engine().set(w_pad = 0.04, h_pad = 0.04, wspace = 0.04, hspace = 0.04)
    marks = []
    for ax, (variable, title) in zip(axes.ravel(), ARGPRINT):
        _panel(ax, title, '', titlesize = PT + 0.5, labelsize = PT)
        ax.tick_params(length = 2.5, pad = 2)
        for v, lab, colour in zip(s['values'], s['labels'], s['colours']):
            lw = 1.7 if np.isclose(v, s['paper']) else 1.0
            for column, dashed, word in (('pre', True, 'pre-reform'), ('reform', False, 'reform')):
                _pathLine(ax, name, (variable, 'rho{:.1f}'.format(v), column), _records(df, {'rho': v}, variable, column),
                          colour, 'o', dashed, lw, csv, plain(lab) + ', ' + word, plain(title), variable, marks)
        _yearAxis(ax, years, years[0])
    entries, ncol = _seriesKey([s], lambda c, paper: Line2D([], [], color = c, linewidth = 1.7 if paper else 1.0),
                               [(Line2D([], [], color = INK['primary'], linewidth = 1.0, linestyle = DASH, marker = 'o',
                                        markersize = 3.4, markerfacecolor = 'white', markeredgewidth = 0.9), 'pre-reform'),
                                (Line2D([], [], color = INK['primary'], linewidth = 1.0, marker = 'o', markersize = 3.4,
                                        markeredgecolor = SURFACE, markeredgewidth = 0.5), 'reform')])
    _printKey(fig, entries, ncol)
    out = _save(fig, name, marks)
    grid = C.ARG['ρGrid']
    note = (r'Levels on the pre-reform path (dashed, open markers) and on the reform path (solid), each economy '
            r'calibrated at its $\rho$, at $\rho = ' + ', '.join('{:g}'.format(v) for v in s['values'][:-1]) + '$ and $'
            + '{:g}'.format(s['values'][-1]) + r'$ of the grid from ' + '{:g} to {:g}'.format(min(grid), max(grid))
            + r'; $\rho = 1$, the paper\textquotesingle s calibration, is drawn heavier. The workweek is normalized so '
            r'that the pre-reform path reads the observed average workweek in ' + str(years[0]) + r'. The gaps between '
            r'the two paths in ' + str(years[0]) + ' and ' + str(years[1]) + r' are the points of figure '
            r'\ref{fig:ARG:EffectOfCRRA} at each $\rho$.')
    return out + [_printNote(name, csv, note)]


def escPathsParametersPrint(k = 1):
    r""" ESC_PathsParameters_print_<cost>: the explorer of page C3 (ESC_PathsParameters) in print under the cost with tau^k
    (eq:esc:budget at k = 1, eq:esc:fk at k = 2), from ESC_Paths.csv. The U.S. baseline path across rho at the workbook xi
    (the top row; at k = 1 its first two panels with the solid lines are the explorer's opening view) and across xi
    under log preferences (the bottom row): workers per retiree (the first series value's, as the explorer), then each
    variable with the design chosen (solid) and pinned (dashed), a line per series value, the paper's heavier. """
    name, csv = 'ESC_PathsParameters_print' + PRINTCOST[k], 'ESC_Paths'
    data = _siteData(csv)
    base = {'country': 'US', 'spec': C.US['esc']['spec'], 'wedgeFrom': 'US', 'cost': C.COSTKEYS[k]}
    rho, xi = _series('rho', C.US['ρTable'], C.US['ρBaseline']), _xiSeries(data)
    spec = {'rho': (dict(base, source = 'main'), rho), 'xi': (dict(base, source = 'xi'), xi)}
    df = _at(data, **base)

    def lines(key, variable):
        where, s = spec[key]
        at = lambda v: dict(where, **{s['field']: v})
        tag = lambda v: s['field'] + '{:.1f}'.format(v)
        if variable == 'nu':
            v = s['values'][0]
            return [dict(parts = (key, variable, 'US', 'chosen'), records = _records(df, at(v), variable, 'chosen'),
                         colour = INK['primary'], marker = 'o', dashed = False, lw = 1.2, series = 'U.S.')]
        return [dict(parts = (key, variable, tag(v), reading), records = _records(df, at(v), variable, reading),
                     colour = c, marker = 'o', dashed = reading == 'pinned', lw = 1.6 if np.isclose(v, s['paper']) else 1.0,
                     series = plain(lab) + ', design ' + reading)
                for v, c, lab in zip(s['values'], s['colours'], s['labels']) for reading in ('chosen', 'pinned')]
    years = sorted(int(y) for y in df['year'].unique())
    entries, ncol = _seriesKey([rho, xi], lambda c, paper: Line2D([], [], color = c, linewidth = 1.6 if paper else 1.0),
                               _readingHandles())
    out = _pathGrid(name, csv, [('rho', r'Across $\rho$,' + '\n' + r'$\xi = {:g}$'.format(xi['paper'])),
                                ('xi', r'Across $\xi$,' + '\n' + r'$\rho = {:g}$'.format(rho['paper']))],
                    lines, years, C.usCalendar()['year0'], entries, ncol)
    note = (r'The U.S.\ baseline path under ' + C.COSTWORDS[k] + r' of equation \eqref{' + C.COSTEQ[k] + r'}, '
            r'recalibrated at each value, the cost parameter included: across $\rho$ at $\xi = ' + '{:g}'.format(xi['paper'])
            + r'$ (top row) and across $\xi$ under log preferences, $\rho = 1$ (bottom row). Solid lines are the path with '
            r'the design chosen, dashed lines with open markers the path with the design pinned at its observed value; '
            r'workers per retiree are the U.S.\ demography, the same in every calibration. Under CRRA preferences the '
            r'workweek with the design pinned is not stored. The dotted line is ' + str(C.usCalendar()['year0'])
            + r', the calibration year; a design chosen at one date applies from the following one.')
    return out + [_printNote(name, csv, note)]


def _countryPath(data, country, wedgeFrom, k):
    """ One country's baseline path at rho = 1 (esc-paths.qmd's countryPath): the U.S.'s 'main' rows, the UK's and
    France's 'host' rows, at the cost parameter `wedgeFrom` ('US' or 'own') under the cost with tau^k. """
    df = _at(data, country = country, spec = C.US['esc']['spec'], rho = 1.0, wedgeFrom = wedgeFrom, cost = C.COSTKEYS[k])
    df = df[df['source'].isin(('main', 'host'))]
    if df['source'].nunique() != 1:
        raise D.MissingInput('ESC_Paths.csv: {} at {} ({})'.format(country, wedgeFrom, sorted(df['source'].unique())))
    return df, {'source': df['source'].iloc[0], 'country': country, 'spec': C.US['esc']['spec'], 'rho': 1.0,
                'wedgeFrom': wedgeFrom, 'cost': C.COSTKEYS[k]}


def escPathsCountriesPrint(k = 1):
    r""" ESC_PathsCountries_print_<cost>: the explorer of page C1 (ESC_PathsCountries) in print under the cost with tau^k
    (eq:esc:budget at k = 1, eq:esc:fk at k = 2), from ESC_Paths.csv. The baseline path with the design chosen of the
    U.S., the UK and France overlaid, under log preferences, at the U.S. cost parameter (the top row; at k = 1 its first
    two panels are the explorer's opening view) and at each country's own (the bottom row): workers per retiree, then
    each variable, the observed designs as open circles. """
    name, csv = 'ESC_PathsCountries_print' + PRINTCOST[k], 'ESC_Paths'
    data = _siteData(csv)

    def lines(wedgeFrom, variable):
        out = []
        for c, (label, colour, marker) in COUNTRYPRINT.items():
            df, where = _countryPath(data, c, wedgeFrom, k)
            reading = 'pinned' if variable == 'nu' else 'chosen'
            out.append(dict(parts = (wedgeFrom, variable, c, reading), records = _records(df, where, variable, reading),
                            colour = colour, marker = marker, dashed = False, lw = 1.2, series = label))
        if variable == 'theta':
            year0 = C.usCalendar()['year0']
            for c, (label, colour, _) in COUNTRYPRINT.items():
                df, where = _countryPath(data, c, wedgeFrom, k)
                rec = [r for r in _records(df, where, variable, 'pinned') if r[0] == year0]
                out.append(dict(observed = True, parts = (wedgeFrom, variable, c, 'observed'), records = rec,
                                colour = colour, series = label + ', observed design'))
        return out
    years = sorted(int(y) for y in data['year'].unique())
    entries = [(Line2D([], [], color = colour, marker = marker, markersize = 3.4, linewidth = 1.2,
                       markeredgecolor = SURFACE, markeredgewidth = 0.5), label)
               for label, colour, marker in COUNTRYPRINT.values()]
    entries.append((Line2D([], [], linestyle = 'none', marker = 'o', markersize = 6.5, markerfacecolor = 'none',
                           markeredgecolor = INK['primary'], markeredgewidth = 1.0), 'observed design'))
    out = _pathGrid(name, csv, [('US', 'U.S. cost\nparameter'), ('own', 'Own cost\nparameter')], lines, years,
                    C.usCalendar()['year0'], entries, len(entries))
    note = (r'The baseline path with the design chosen, by country, under log preferences ($\rho = 1$) and '
            + C.COSTWORDS[k] + r' of equation \eqref{' + C.COSTEQ[k] + r'}. Each country keeps its own calibration and '
            r'demography; the cost parameter is the U.S.\ one (top row) or the country\textquotesingle s own (bottom '
            r'row), the one at which its electorate re-elects its observed design. A design chosen at one date applies '
            r'from the following one. Open circles are the observed designs; the dotted line is '
            + str(C.usCalendar()['year0']) + ', the calibration year.')
    return out + [_printNote(name, csv, note)]


def escPathsReadingsPrint(k = 1, wedgeFrom = 'US'):
    r""" ESC_PathsReadings_print_<cost> (`wedgeFrom` 'US') and ESC_PathsReadingsOwn_print_<cost> ('own'): the explorer of
    page C1 (ESC_PathsReadings) in print under the cost with tau^k (eq:esc:budget at k = 1, eq:esc:fk at k = 2), from
    ESC_Paths.csv. A row per country, at the U.S. cost parameter (the U.S. row at k = 1, its first two panels, is the
    explorer's opening view) or, for the UK and France, at its own: workers per retiree, then each variable with the
    design chosen (solid) and pinned at the observed value (dashed). """
    own = wedgeFrom == 'own'
    name, csv = 'ESC_PathsReadings' + ('Own' if own else '') + '_print' + PRINTCOST[k], 'ESC_Paths'
    data = _siteData(csv)
    countries = [c for c in COUNTRYPRINT if not (own and c == 'US')]

    def lines(c, variable):
        label, colour, marker = COUNTRYPRINT[c]
        df, where = _countryPath(data, c, wedgeFrom, k)
        readings = ('chosen',) if variable == 'nu' else ('chosen', 'pinned')
        return [dict(parts = (c, variable, c, reading), records = _records(df, where, variable, reading), colour = colour,
                     marker = marker, dashed = reading == 'pinned', lw = 1.2, series = label + ', design ' + reading)
                for reading in readings]
    years = sorted(int(y) for y in data['year'].unique())
    out = _pathGrid(name, csv, [(c, COUNTRYPRINT[c][0]) for c in countries], lines, years, C.usCalendar()['year0'],
                    _readingHandles(), 2)
    note = (r'The baseline path of each country with the design chosen (solid) and with it pinned at the '
            r'country\textquotesingle s observed value throughout (dashed, open markers), under log preferences '
            r'($\rho = 1$) and ' + C.COSTWORDS[k] + r' of equation \eqref{' + C.COSTEQ[k] + '}, '
            + (r'the UK and France each at its own cost parameter, the one at which its electorate re-elects its observed '
               r'design (the U.S.\ at its own is the U.S.\ at the U.S.\ parameter). ' if own else
               r'every country at the U.S.\ cost parameter. ')
            + r'Each country keeps its own calibration and demography; the dotted line is ' + str(C.usCalendar()['year0'])
            + ', the calibration year.')
    return out + [_printNote(name, csv, note)]
