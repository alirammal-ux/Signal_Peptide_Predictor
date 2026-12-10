"""Draw a diagram of each final model:
von_heijne/von_heijne_architecture.png, svm/svm_architecture.png, cnn/cnn_architecture.png (minimal),
and cnn/sigcnn_architecture.png (CNN with tensor shapes, padding mask and legend, for the paper).

usage:  python 5_final_models/draw_model_diagrams.py
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, Polygon, Rectangle

HERE = Path(__file__).resolve().parent

plt.rcParams.update({
    'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm', 'axes.unicode_minus': False, 'axes.formatter.use_mathtext': True,
    'savefig.dpi': 200, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.15, 'savefig.facecolor': 'white',
})

# colours of the layer types (same as the original CNN diagram)
INPUT, CONV, RELU, NORM, DROP, LINEAR, POOL = '#ececec', '#7fa7db', '#a9d18e', '#ffd966', '#d9d9d9', '#82d3f5', '#f8cbad'
RED, NOTE = '#c0392b', '#7f7f7f'

H = 0.5      # height of a layer
GAP = 0.45   # length of the arrows between blocks
W = 4.4      # width of a full-width block
INCH = 0.58  # inches per drawing unit: the same for every diagram, so text and boxes have the same size


def text(ax, x, y, s, size=11, color='black', ha='center', va='center'):
    ax.text(x, y, s, fontsize=size, color=color, ha=ha, va=va)


def note(ax, x, y, s):
    text(ax, x, y, s, size=9.5, color=NOTE, ha='left')


def arrow(ax, x0, y0, x1, y1, dashed=False):
    ax.annotate('', xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle='-|>', color='black', lw=1.3, mutation_scale=11,
                                shrinkA=0, shrinkB=0, linestyle='--' if dashed else '-'))


def stack(ax, x, top, layers, w=W, h=H):
    """Contiguous layers [(label, colour), ...] of height h from `top` downwards; returns the bottom y."""
    for i, (label, color) in enumerate(layers):
        y = top - (i + 0.5) * h
        ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, facecolor=color, edgecolor='white', lw=1))
        text(ax, x, y, label)
    return top - len(layers) * h


def concat(ax, x, y, s=1.0, label=True):
    ax.add_patch(Ellipse((x, y), 1.5 * s, 0.45 * s, fill=False, edgecolor=RED, lw=1.6, linestyle=(0, (3, 2))))
    if label:
        text(ax, x, y, 'CONCAT', size=8)


def maxpool(ax, x, y, s=1.0, label=True):
    w, h = 1.0 * s, 0.45 * s
    ax.add_patch(Polygon([(x - w / 2, y + h / 2), (x + w / 2, y + h / 2), (x + w / 2, y), (x, y - h / 2), (x - w / 2, y)],
                         closed=True, fill=False, edgecolor=RED, lw=1.6))
    if label:
        text(ax, x, y + 0.05, 'MP', size=9, color=RED)


def product(ax, x, y, r=0.22):
    """Element-wise product with the padding mask: a red circle with a cross."""
    ax.add_patch(Circle((x, y), r, fill=False, edgecolor=RED, lw=1.8))
    d = r * 0.7
    ax.plot([x - d, x + d], [y - d, y + d], color=RED, lw=1.8)
    ax.plot([x - d, x + d], [y + d, y - d], color=RED, lw=1.8)


def dashed(ax, xs, ys):
    ax.plot(xs, ys, color='black', lw=1.3, linestyle='--')


def save(fig, ax, path, xlim, ylim):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect('equal')
    ax.axis('off')
    fig.subplots_adjust(0, 0, 1, 1)
    fig.set_size_inches((xlim[1] - xlim[0]) * INCH, (ylim[1] - ylim[0]) * INCH)
    fig.savefig(path)
    plt.close(fig)
    print(f'saved {path.relative_to(HERE.parent)}')


def von_heijne():
    fig, ax = plt.subplots()
    text(ax, 0, 0, 'Input: protein sequence', size=12.5)
    y = -0.3
    arrow(ax, 0, y, 0, y - GAP)
    y = stack(ax, 0, y - GAP, [('Sliding window, 15 residues', INPUT)])
    arrow(ax, 0, y, 0, y - GAP)
    y = stack(ax, 0, y - GAP, [(r'PSWM: 15 $\times$ 20 weights', CONV)])
    arrow(ax, 0, y, 0, y - GAP)
    y = stack(ax, 0, y - GAP, [('Window score: sum of the weights', POOL), ('Max over the windows', POOL)])
    arrow(ax, 0, y, 0, y - GAP)
    y = stack(ax, 0, y - GAP, [(r'score $\geq$ 9.27', LINEAR)])
    arrow(ax, 0, y, 0, y - GAP)
    text(ax, 0, y - GAP - 0.25, 'Output: SP or non-SP', size=12.5)
    save(fig, ax, HERE / 'von_heijne' / 'von_heijne_architecture.png', (-2.5, 2.5), (y - GAP - 0.55, 0.35))


def svm():
    fig, ax = plt.subplots()
    text(ax, 0, 0, 'Input: protein sequence', size=12.5)
    text(ax, 0, -0.38, 'first 40 residues', size=9.5, color=NOTE)
    y = -0.65
    xs, w = (-1.1, 1.1), 2.1
    ax.plot([0, 0], [y, y - 0.2], color='black', lw=1.3)
    ax.plot([xs[0], xs[1]], [y - 0.2, y - 0.2], color='black', lw=1.3)
    for x in xs:
        arrow(ax, x, y - 0.2, x, y - GAP)
    top = y - GAP
    stack(ax, xs[0], top, [('AAindex profiles', CONV)], w=w)
    stack(ax, xs[1], top, [('Composition', CONV)], w=w)
    text(ax, xs[0], top - H - 0.3, '9 scales\n17 features', size=9.5, color=NOTE)
    text(ax, xs[1], top - H - 0.3, 'first 22 residues\n20 features', size=9.5, color=NOTE)
    y = top - H - 0.6
    cy = y - 0.6
    for x in xs:
        arrow(ax, x, y, 0 + (0.45 if x > 0 else -0.45), cy + 0.2)
    concat(ax, 0, cy)
    note(ax, 0.95, cy, '37')
    y = cy - 0.23
    arrow(ax, 0, y, 0, y - GAP)
    y = stack(ax, 0, y - GAP, [('Standardisation', NORM), ('Top 35 features (Random Forest)', DROP)])
    arrow(ax, 0, y, 0, y - GAP)
    y = stack(ax, 0, y - GAP, [('SVM, RBF kernel', LINEAR)])
    note(ax, W / 2 + 0.2, y + H / 2, r'$C = 4$, $\gamma = 0.0143$')
    arrow(ax, 0, y, 0, y - GAP)
    text(ax, 0, y - GAP - 0.25, 'Output: decision function', size=12.5)
    text(ax, 0, y - GAP - 0.63, r'SP if $>$ 0', size=9.5, color=NOTE)
    save(fig, ax, HERE / 'svm' / 'svm_architecture.png', (-2.5, 5.2), (y - GAP - 0.9, 0.35))


def cnn():
    fig, ax = plt.subplots()
    text(ax, 0, 0, 'Input: one-hot sequence', size=12.5)
    text(ax, 0, -0.38, r'120 $\times$ 20, padding masked', size=9.5, color=NOTE)
    y = -0.65
    xs, w = (-1.45, 0, 1.45), 1.35
    ax.plot([0, 0], [y, y - 0.2], color='black', lw=1.3)
    ax.plot([xs[0], xs[2]], [y - 0.2, y - 0.2], color='black', lw=1.3)
    for x in xs:
        arrow(ax, x, y - 0.2, x, y - GAP)
    top = y - GAP
    for x, k in zip(xs, (5, 9, 15)):
        stack(ax, x, top, [(f'Conv (16)\nk = {k}', CONV)], w=w, h=0.85)
    y = top - 0.85
    cy = y - 0.6
    for x in xs:
        arrow(ax, x, y, x * 0.35, cy + 0.2)
    concat(ax, 0, cy)
    note(ax, W / 2 + 0.2, cy, r'48 $\times$ 120')
    y = cy - 0.23
    arrow(ax, 0, y, 0, y - 0.3)
    y = stack(ax, 0, y - 0.3, [('ReLU', RELU), ('LayerNorm', NORM), ('Dropout', DROP)], w=2.6)
    arrow(ax, 0, y, 0, y - 0.25)
    maxpool(ax, 0, y - 0.5)
    note(ax, W / 2 + 0.2, y - 0.5, r'48 $\times$ 60')
    y = y - 0.75
    arrow(ax, 0, y, 0, y - 0.3)
    y = stack(ax, 0, y - 0.3, [('Conv (64), k = 9', CONV), ('ReLU', RELU), ('LayerNorm', NORM), ('Dropout', DROP)], w=2.6)
    arrow(ax, 0, y, 0, y - 0.25)
    maxpool(ax, 0, y - 0.5)
    note(ax, W / 2 + 0.2, y - 0.5, r'64 $\times$ 30')
    y = y - 0.75
    xs, w = (-1.05, 1.05), 1.9
    ax.plot([0, 0], [y, y - 0.2], color='black', lw=1.3)
    ax.plot([xs[0], xs[1]], [y - 0.2, y - 0.2], color='black', lw=1.3)
    for x in xs:
        arrow(ax, x, y - 0.2, x, y - GAP)
    top = y - GAP
    stack(ax, xs[0], top, [('Masked max', POOL)], w=w)
    stack(ax, xs[1], top, [('Masked mean', POOL)], w=w)
    y = top - H
    cy = y - 0.6
    for x in xs:
        arrow(ax, x, y, x * 0.4, cy + 0.2)
    concat(ax, 0, cy)
    note(ax, W / 2 + 0.2, cy, '128')
    y = cy - 0.23
    arrow(ax, 0, y, 0, y - 0.3)
    y = stack(ax, 0, y - 0.3, [('Linear (64)', LINEAR), ('ReLU', RELU), ('Dropout', DROP), ('Linear (1)', LINEAR)], w=2.6)
    arrow(ax, 0, y, 0, y - GAP)
    text(ax, 0, y - GAP - 0.25, 'Output: P(SP) after sigmoid', size=12.5)
    text(ax, 0, y - GAP - 0.63, r'SP if $\geq$ 0.5', size=9.5, color=NOTE)
    save(fig, ax, HERE / 'cnn' / 'cnn_architecture.png', (-2.4, 3.6), (y - GAP - 0.9, 0.35))


def cnn_detailed():
    """The CNN with tensor shapes (B = batch size), the padding mask and a legend."""
    fig, ax = plt.subplots()
    MX = -4.7                      # x of the mask path
    RX = 1.95                      # x of the labels right of the main stacks
    SW = 3.2                       # width of the main stacks
    grey = dict(size=9.5, color=NOTE)

    text(ax, 0, 0, 'Input: one-hot sequence', size=13)
    text(ax, 0, -0.4, '(B, 120, 20)', **grey)
    text(ax, MX, -0.4, 'lens (B,)', **grey)
    y = -0.65
    arrow(ax, 0, y, 0, y - 0.4)
    arrow(ax, MX, y, MX, y - 0.4)
    top = y - 0.4
    y = stack(ax, 0, top, [('Transpose', INPUT)], w=2.6)
    stack(ax, MX, top, [('Mask', INPUT)], w=1.8)
    note(ax, 1.5, top - H / 2, '(B, 20, 120)')
    mask_y = y

    # MultiKernelBlock: three parallel convolutions
    xs, bw = (-2.2, 0, 2.2), 2.0
    ax.plot([0, 0], [y, y - 0.2], color='black', lw=1.3)
    ax.plot([xs[0], xs[2]], [y - 0.2, y - 0.2], color='black', lw=1.3)
    for x in xs:
        arrow(ax, x, y - 0.2, x, y - 0.45)
    top = y - 0.45
    for x, k in zip(xs, (5, 9, 15)):
        stack(ax, x, top, [(f'Conv1D (16)\nk = {k}', CONV)], w=bw, h=0.85)
    text(ax, 3.5, top - 0.25, 'MultiKernelBlock', size=12, ha='left')
    text(ax, 3.5, top - 0.62, '3 parallel convs', ha='left', **grey)
    y = top - 0.85
    cy = y - 0.6
    for x in xs:
        arrow(ax, x, y, x * 0.3, cy + 0.22)
    concat(ax, 0, cy)
    note(ax, 0.95, cy, '(B, 48, 120)')
    y = cy - 0.23
    arrow(ax, 0, y, 0, y - 0.3)
    y = stack(ax, 0, y - 0.3, [('ReLU', RELU), ('LayerNorm', NORM), ('Dropout1d', DROP)], w=SW)

    def mask_and_pool(y, mask_top, shape_mask, shape_out, shape_mask_pooled):
        """Product with the mask, then max-pooling of both the features and the mask; returns (y, mask y)."""
        py = y - 0.55
        arrow(ax, 0, y, 0, py + 0.22)
        product(ax, 0, py)
        dashed(ax, [MX, MX], [mask_top, py])
        ax.plot(MX, py, 'o', color='black', ms=3.5)
        arrow(ax, MX, py, -0.22, py, dashed=True)
        text(ax, MX + 0.25, py + 0.2, shape_mask, ha='left', **grey)
        arrow(ax, 0, py - 0.22, 0, py - 0.52)
        arrow(ax, MX, py, MX, py - 0.52, dashed=True)
        my = py - 0.75
        maxpool(ax, 0, my)
        maxpool(ax, MX, my)
        note(ax, 0.75, my, shape_out)
        note(ax, MX + 0.75, my, shape_mask_pooled)
        return my - 0.23, my - 0.23

    y, mask_y = mask_and_pool(y, mask_y, '(B, 1, 120)', '(B, 48, 60)', '(B, 1, 60)')

    # ConvBlock
    arrow(ax, 0, y, 0, y - 0.3)
    top = y - 0.3
    y = stack(ax, 0, top, [('Conv1D (64), k = 9', CONV), ('ReLU', RELU), ('LayerNorm', NORM), ('Dropout1d', DROP)], w=SW)
    text(ax, RX, top - 0.75, 'ConvBlock', size=12, ha='left')
    text(ax, RX, top - 1.12, '(B, 64, 60)', ha='left', **grey)
    y, mask_y = mask_and_pool(y, mask_y, '(B, 1, 60)', '(B, 64, 30)', '(B, 1, 30)')

    # masked global pooling
    xs, bw, bh = (-1.25, 1.25), 2.2, 0.85
    ax.plot([0, 0], [y, y - 0.2], color='black', lw=1.3)
    ax.plot([xs[0], xs[1]], [y - 0.2, y - 0.2], color='black', lw=1.3)
    for x in xs:
        arrow(ax, x, y - 0.2, x, y - 0.55)
    top = y - 0.55
    for x, name in zip(xs, ('Masked max', 'Masked mean')):
        stack(ax, x, top, [('', POOL)], w=bw, h=bh)
        text(ax, x, top - 0.28, name)
        text(ax, x, top - 0.6, '(B, 64)', **grey)
    frame_y = top - bh / 2
    ax.add_patch(FancyBboxPatch((xs[0] - bw / 2 - 0.25, top - bh - 0.25), xs[1] - xs[0] + bw + 0.5, bh + 0.5,
                                boxstyle='round,pad=0,rounding_size=0.15', fill=False, edgecolor=NOTE, lw=1.2,
                                linestyle='--'))
    text(ax, xs[1] + bw / 2 + 0.45, frame_y, 'padding ignored', ha='left', **grey)
    dashed(ax, [MX, MX], [mask_y, frame_y])
    arrow(ax, MX, frame_y, xs[0] - bw / 2 - 0.25, frame_y, dashed=True)
    y = top - bh
    cy = y - 0.75
    for x in xs:
        arrow(ax, x, y, x * 0.4, cy + 0.22)
    concat(ax, 0, cy)
    note(ax, 0.95, cy, '(B, 128)')
    y = cy - 0.23

    # head
    arrow(ax, 0, y, 0, y - 0.3)
    top = y - 0.3
    y = stack(ax, 0, top, [('Linear (64)', LINEAR), ('ReLU', RELU), ('Dropout', DROP), ('Linear (1)', LINEAR)], w=SW)
    text(ax, RX, top - 0.75, 'Head', size=12, ha='left')
    text(ax, RX, top - 1.12, r'(B, 128) $\rightarrow$ (B, 1)', ha='left', **grey)
    arrow(ax, 0, y, 0, y - GAP)
    text(ax, 0, y - GAP - 0.3, 'Output: one logit per sequence', size=13)
    text(ax, 0, y - GAP - 0.7, '(B,) after squeeze; sigmoid gives the probability', **grey)

    # legend
    ly = y - GAP - 1.6
    cx = 1.1
    text(ax, cx, ly, 'Legend', size=13)
    cols = [-5.4, -2.65, 0.1, 2.85, 5.75]
    rows = [ly - 0.75, ly - 1.45]
    for x, (name, color) in zip(cols, [('Conv1D', CONV), ('LayerNorm', NORM), ('ReLU', RELU), ('Dropout', DROP), ('Linear', LINEAR)]):
        ax.add_patch(Rectangle((x - 0.35, rows[0] - 0.17), 0.7, 0.34, facecolor=color, edgecolor='none'))
        text(ax, x + 0.55, rows[0], name, ha='left')
    x0, x1, x2, x3, x4 = cols
    ax.add_patch(Rectangle((x0 - 0.35, rows[1] - 0.17), 0.7, 0.34, facecolor=POOL, edgecolor='none'))
    text(ax, x0 + 0.55, rows[1], 'Global pool', ha='left')
    maxpool(ax, x1, rows[1], s=0.7, label=False)
    text(ax, x1 + 0.55, rows[1], 'MaxPool (2)', ha='left')
    concat(ax, x2, rows[1], s=0.5, label=False)
    text(ax, x2 + 0.55, rows[1], 'Concat', ha='left')
    product(ax, x3, rows[1], r=0.17)
    text(ax, x3 + 0.55, rows[1], 'Mask product', ha='left')
    arrow(ax, x4 - 0.25, rows[1], x4 + 0.4, rows[1], dashed=True)
    text(ax, x4 + 0.55, rows[1], 'Mask path', ha='left')

    save(fig, ax, HERE / 'cnn' / 'sigcnn_architecture.png', (-5.9, 8.1), (rows[1] - 0.5, 0.4))


if __name__ == '__main__':
    von_heijne()
    svm()
    cnn()
    cnn_detailed()
