"""One style for every figure of the paper: STIXGeneral (Times-like, bundled with matplotlib), ticks in, column widths of 8.6 and 17.8 cm, and one colour and marker per family that every figure uses."""
CM = 1 / 2.54
ONE = 8.6 * CM       # single column
TWO = 17.8 * CM      # double column

INK, GRID = '#222222', '0.75'
# Families of arrangements: colour, marker, label. Black is the lattice, a neutral reference rather than a categorical hue.
FAM = {'lattice': ('#222222', 'o', 'lattice'),
       'perturbed-matchw': ('#7a4fd0', 's', r'perturbed ($w_1$)'),
       'perturbed-matchv': ('#7a4fd0', 'D', 'perturbed (traps)'),
       'perturbed-matchs': ('#7a4fd0', '^', r'perturbed ($\sigma_m$)'),
       'stealthy-chi0.45': ('#2a78d6', 's', r'stealthy $\chi=0.45$'),
       'stealthy-chi0.3': ('#2a78d6', 'D', r'stealthy $\chi=0.3$'),
       'stealthy-chi0.1': ('#2a78d6', '^', r'stealthy $\chi=0.1$'),
       'fluid': ('#eb6834', 'o', 'matched fluid'),
       'rsa': ('#3a9a5b', 'v', 'RSA')}
STEALTHY, FLUID, PERTURBED, LATTICE, RSA = '#2a78d6', '#eb6834', '#7a4fd0', '#222222', '#3a9a5b'


MARK_ALPHA, LINE_ALPHA = 0.55, 0.75   # translucent marker faces and lines, so that points that coincide remain visible


def mark(col, hollow=False):
    """Colours of a series whose points may overlap others: translucent face, opaque edge, translucent line and error bars."""
    from matplotlib.colors import to_rgba
    return dict(color=to_rgba(col, LINE_ALPHA), mfc='none' if hollow else to_rgba(col, MARK_ALPHA), mec=col, mew=0.8)


def setup():
    import matplotlib
    matplotlib.use('pdf')
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 8, 'axes.labelsize': 8,
        'axes.titlesize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 6.5,
        'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.minor.width': 0.4,
        'ytick.minor.width': 0.4, 'xtick.major.size': 3, 'ytick.major.size': 3, 'xtick.minor.size': 1.8,
        'ytick.minor.size': 1.8, 'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True,
        'ytick.right': True, 'legend.frameon': False, 'legend.handlelength': 1.6, 'lines.linewidth': 0.9,
        'lines.markersize': 3.5, 'errorbar.capsize': 1.5, 'pdf.fonttype': 42, 'savefig.dpi': 600,
        'figure.constrained_layout.use': True, 'figure.constrained_layout.h_pad': 0.03,
        'figure.constrained_layout.w_pad': 0.03,
    })
    return plt


def label(ax, letter, text=''):
    """Panel letter, (a), as a left-aligned title above the axes (never on the data)."""
    ax.set_title(f'({letter}) {text}'.rstrip(), loc='left')
