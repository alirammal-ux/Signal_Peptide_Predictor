"""Draw models_overview.png (the four final models side by side, for the main README) and a diagram of each final model:
von_heijne/von_heijne_architecture.png, svm/svm_architecture.png, cnn/cnn_architecture.png,
esm/esm_architecture.png (minimal), cnn/sigcnn_architecture.png and esm/esm_detailed_architecture.png
(tensor shapes, padding mask and legend, for the paper).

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
ESM = '#cbbcea'                    # the frozen protein language model (token embedding in the detailed diagram)
ESM_LAST = '#7e6bc4'               # the last ESM-2 layer, the one whose hidden state is used
ATTN, LAYER_EDGE, LAYER_FILL = '#f4b6c2', '#8e7cc3', '#f7f4fc'   # self-attention; frame of the inside of a layer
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


def residual_sum(ax, x, y, r=0.2):
    """Sum of a residual connection: a black circle with a plus."""
    ax.add_patch(Circle((x, y), r, fill=False, edgecolor='black', lw=1.5))
    d = r * 0.7
    ax.plot([x - d, x + d], [y, y], color='black', lw=1.5)
    ax.plot([x, x], [y - d, y + d], color='black', lw=1.5)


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


def esm():
    """The final ESM-2 model (model B): frozen ESM-2, per-residue embeddings of layer 33, small CNN."""
    fig, ax = plt.subplots()
    text(ax, 0, 0, 'Input: protein sequence', size=12.5)
    text(ax, 0, -0.38, 'first 200 residues', size=9.5, color=NOTE)
    y = -0.65
    arrow(ax, 0, y, 0, y - GAP)
    y = stack(ax, 0, y - GAP, [('ESM-2 650M (frozen)', ESM)], w=2.6)
    note(ax, W / 2 + 0.2, y + H / 2, 'layer 33')
    arrow(ax, 0, y, 0, y - GAP)
    y = stack(ax, 0, y - GAP, [('Embeddings, residues 1 to 100', INPUT)], w=3.4)
    note(ax, W / 2 + 0.2, y + H / 2, r'100 $\times$ 1280, padding masked')
    arrow(ax, 0, y, 0, y - GAP)
    y = stack(ax, 0, y - GAP, [('Conv (128), k = 1', CONV)], w=2.6)
    note(ax, W / 2 + 0.2, y + H / 2, r'128 $\times$ 100')
    arrow(ax, 0, y, 0, y - GAP)
    top = y - GAP
    y = stack(ax, 0, top, [('Conv (128), k = 9', CONV), ('ReLU', RELU), ('LayerNorm', NORM), ('Dropout', DROP)], w=2.6)
    note(ax, W / 2 + 0.2, top - 2 * H, r'128 $\times$ 100')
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
    note(ax, W / 2 + 0.2, cy, '256')
    y = cy - 0.23
    arrow(ax, 0, y, 0, y - 0.3)
    y = stack(ax, 0, y - 0.3, [('Linear (64)', LINEAR), ('ReLU', RELU), ('Dropout', DROP), ('Linear (1)', LINEAR)], w=2.6)
    arrow(ax, 0, y, 0, y - GAP)
    text(ax, 0, y - GAP - 0.25, 'Output: P(SP) after sigmoid', size=12.5)
    text(ax, 0, y - GAP - 0.63, r'SP if $>$ 0.5', size=9.5, color=NOTE)
    save(fig, ax, HERE / 'esm' / 'esm_architecture.png', (-2.4, 5.2), (y - GAP - 0.9, 0.35))


def esm_detailed():
    """The final ESM-2 model with tensor shapes (B = batch size, T = tokens), parameters and a legend.
    Top, left to right: the frozen ESM-2 (run once per protein to make the stored embeddings), with its 33 layers, the
    inside of one layer, and the last hidden state that is used. Below, top to bottom: the trained network.
    ESM-2 650M (facebook/esm2_t33_650M_UR50D): 33 pre-LayerNorm transformer layers of width 1280, 20 attention heads,
    feed-forward 1280 -> 5120 -> 1280 with GELU, rotary position embeddings, 33-token vocabulary. Parameters per layer:
    attention 4 x (1280 x 1280 + 1280) = 6,558,720; feed-forward 2 x 1280 x 5120 + 5120 + 1280 = 13,113,600;
    two LayerNorms 5,120; total 19,677,440 (x 33 + token embedding 42,240 + final LayerNorm 2,560 = 649.4 M)."""
    fig, ax = plt.subplots()
    MX = -4.7                      # x of the mask path
    RX = 1.95                      # x of the labels right of the main stacks
    SW = 3.2                       # width of the main stacks
    X0 = -10.0                     # left edge of the ESM-2 row; the trained network is centred on x = 0
    grey = dict(size=9.5, color=NOTE)

    def note2(yc, line1, line2):
        note(ax, RX, yc + 0.17, line1)
        note(ax, RX, yc - 0.17, line2)

    def lines(x, y, rows):
        """Grey lines centred on x, from y downwards."""
        for i, s in enumerate(rows):
            text(ax, x, y - 0.33 * i, s, **grey)

    def hbox(x_left, w, yc, label, color, h=1.0, edge=None):
        """Box of a left-to-right flow; returns its right edge."""
        ax.add_patch(Rectangle((x_left, yc - h / 2), w, h, facecolor=color, edgecolor=edge or 'white', lw=2 if edge else 1))
        text(ax, x_left + w / 2, yc, label)
        return x_left + w

    # ---- frozen ESM-2, left to right
    text(ax, X0 + 1.1, 0.2, 'Input: protein\nsequence', size=13)
    text(ax, X0 + 1.1, -0.6, 'first 200 residues', **grey)
    arrow(ax, X0 + 2.4, 0, X0 + 2.9, 0)
    x = hbox(X0 + 2.9, 1.8, 0, 'Tokenizer', INPUT)
    lines(X0 + 3.8, -0.85, ['33 tokens', r'adds $<$cls$>$, $<$eos$>$', r'(B, T),  T $\leq$ 202'])
    arrow(ax, x, 0, x + 0.5, 0)
    x = hbox(x + 0.5, 1.9, 0, 'Token\nembedding', ESM)
    lines(x - 0.95, -0.85, ['(B, T, 1280)', 'hidden state 0', '42,240 parameters'])
    arrow(ax, x, 0, x + 0.5, 0)

    # the 33 layers, the last one highlighted
    bars_left, pitch, bw, bh = x + 0.5, 0.27, 0.19, 2.0
    for i in range(33):
        bx = bars_left + i * pitch
        ax.add_patch(Rectangle((bx, -bh / 2), bw, bh, facecolor=ESM_LAST if i == 32 else ESM, edgecolor='none'))
        text(ax, bx + bw / 2, -bh / 2 - 0.22, str(i + 1), size=7, color='black' if i == 32 else NOTE)
    bars_right = bars_left + 32 * pitch + bw
    bars_c = (bars_left + bars_right) / 2
    text(ax, bars_c, bh / 2 + 0.35, r'33 transformer layers (frozen):  19.7 M parameters each', size=11)
    lines(bars_c, -1.62, ['output of layer l: hidden state l, (B, T, 1280)', 'hidden states 0 to 32: not used'])
    arrow(ax, bars_right, 0, bars_right + 0.5, 0)
    x = hbox(bars_right + 0.5, 1.9, 0, 'Final\nLayerNorm', NORM)
    text(ax, x - 0.95, 0.8, 'after layer 33 only', **grey)
    arrow(ax, x, 0, x + 0.5, 0)
    hs_c = x + 0.5 + 0.95
    row_right = hbox(x + 0.5, 1.9, 0, 'Hidden\nstate 33', INPUT, edge=RED)
    lines(hs_c, 1.13, ['the last: used', '(B, T, 1280)'])

    # inside each layer: a zoom above the 33 layers
    yc = 4.15
    c_left, c_right, c_bottom, c_top = X0 + 2.3, X0 + 18.2, yc - 1.75, yc + 1.55
    ax.add_patch(FancyBboxPatch((c_left, c_bottom), c_right - c_left, c_top - c_bottom, boxstyle='round,pad=0,rounding_size=0.15',
                                facecolor=LAYER_FILL, edgecolor=LAYER_EDGE, lw=1.3, zorder=0))
    for xb, xc in ((bars_left, c_left), (bars_right, c_right)):
        ax.plot([xb, xc], [bh / 2, c_bottom], color=LAYER_EDGE, lw=1.1, linestyle=(0, (4, 3)))
    text(ax, c_left + 0.25, c_top - 0.35, 'Inside each of the 33 layers', size=12, ha='left')

    def hresidual(x_branch, x_sum):
        """Residual connection above the flow, from the dot at x_branch to the sum at x_sum."""
        ax.plot(x_branch, yc, 'o', color='black', ms=3.5)
        ax.plot([x_branch, x_branch, x_sum], [yc, yc + 0.75, yc + 0.75], color='black', lw=1.3)
        arrow(ax, x_sum, yc + 0.75, x_sum, yc + 0.2)
        residual_sum(ax, x_sum, yc)

    text(ax, c_left + 0.85, yc, 'hidden\nstate l - 1', **grey)
    x = c_left + 1.55
    arrow(ax, x, yc, x + 0.55, yc)
    branch, start = x + 0.25, x + 0.55
    x = hbox(start, 1.4, yc, 'LayerNorm', NORM, h=0.8)
    x = hbox(x, 2.0, yc, 'Self-attention', ATTN, h=0.8)
    lines((start + x) / 2, yc - 0.72, [r'multi-head: 20 heads $\times$ 64', 'rotary positions; padding masked',
                                        '6.56 M parameters'])
    arrow(ax, x, yc, x + 0.5, yc)
    hresidual(branch, x + 0.7)
    x += 0.9
    arrow(ax, x, yc, x + 0.6, yc)
    branch, start = x + 0.25, x + 0.6
    x = hbox(start, 1.4, yc, 'LayerNorm', NORM, h=0.8)
    x = hbox(x, 1.85, yc, 'Linear (5120)', LINEAR, h=0.8)
    x = hbox(x, 0.9, yc, 'GELU', RELU, h=0.8)
    x = hbox(x, 1.85, yc, 'Linear (1280)', LINEAR, h=0.8)
    lines((start + x) / 2, yc - 0.72, ['feed-forward, position by position', '(B, T, 5120) between the Linear',
                                        '13.1 M parameters'])
    arrow(ax, x, yc, x + 0.5, yc)
    hresidual(branch, x + 0.7)
    arrow(ax, x + 0.9, yc, x + 1.4, yc)
    text(ax, x + 2.05, yc, 'hidden\nstate l', **grey)

    # from the last hidden state to the stored embeddings, then down to the trained network
    ye = -2.45
    ax.plot([hs_c, hs_c, 0], [-0.5, ye, ye], color='black', lw=1.3)
    arrow(ax, 0, ye, 0, ye - 0.45)
    top = ye - 0.45
    y = stack(ax, 0, top, [('Residues 1 to 100', INPUT)], w=SW)
    note(ax, RX, top - H / 2, r'drop $<$cls$>$: residue i is token i;  (B, 100, 1280)')
    arrow(ax, 0, y, 0, y - 0.4)
    top = y - 0.4
    y = stack(ax, 0, top, [('Padding set to 0', INPUT)], w=SW)
    note2(top - H / 2, 'positions after min(length, 100)', r'stored: 9728 $\times$ 100 $\times$ 1280, float16 (2.5 GB)')
    text(ax, X0 + 0.05, ye + 0.3, 'ESM-2 650M: pre-trained on UniRef50\nby masked language modelling,\n'
         r'$\approx$ 650 M parameters; frozen, run' '\nin float16 once per protein;\nthe embeddings are stored',
         ha='left', va='top', **grey)
    div = y - 0.4
    ax.plot([X0, row_right + 0.3], [div, div], color=NOTE, lw=1.2, linestyle='--')
    text(ax, X0 + 0.05, div - 0.3, 'Trained network', ha='left', va='top', size=12)
    ax.plot([0, 0], [y, div - 0.3], color='black', lw=1.3)

    # the trained network
    y = div - 0.3
    text(ax, MX, y - 0.05, 'lens (B,)', **grey)
    arrow(ax, 0, y, 0, y - 0.45)
    arrow(ax, MX, y - 0.25, MX, y - 0.45)
    top = y - 0.45
    y = stack(ax, 0, top, [('Transpose', INPUT)], w=2.6)
    stack(ax, MX, top, [('Mask', INPUT)], w=1.8)
    note(ax, 1.5, top - H / 2, '(B, 1280, 100)')
    mask_y = y

    def mask_product(y, mask_top, shape_mask):
        """Product with the padding mask (no pooling: the length stays 100); returns the y below the product."""
        py = y - 0.55
        arrow(ax, 0, y, 0, py + 0.22)
        product(ax, 0, py)
        dashed(ax, [MX, MX], [mask_top, py])
        ax.plot(MX, py, 'o', color='black', ms=3.5)
        arrow(ax, MX, py, -0.22, py, dashed=True)
        text(ax, MX + 0.25, py + 0.2, shape_mask, ha='left', **grey)
        return py - 0.22

    # projection
    arrow(ax, 0, y, 0, y - 0.3)
    top = y - 0.3
    y = stack(ax, 0, top, [('Conv1D (128), k = 1', CONV)], w=SW)
    text(ax, RX, top - 0.05, 'Projection', size=12, ha='left')
    text(ax, RX, top - 0.42, '(B, 128, 100);  163,968 parameters', ha='left', **grey)
    y = mask_product(y, mask_y, '(B, 1, 100)')
    mask_y = y + 0.22

    # ConvBlock
    arrow(ax, 0, y, 0, y - 0.3)
    top = y - 0.3
    y = stack(ax, 0, top, [('Conv1D (128), k = 9', CONV), ('ReLU', RELU), ('LayerNorm', NORM), ('Dropout1d (0.2)', DROP)], w=SW)
    text(ax, RX, top - 0.75, 'ConvBlock', size=12, ha='left')
    text(ax, RX, top - 1.12, '(B, 128, 100);  147,840 parameters', ha='left', **grey)
    y = mask_product(y, mask_y, '(B, 1, 100)')
    mask_y = y + 0.22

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
        text(ax, x, top - 0.6, '(B, 128)', **grey)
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
    note(ax, 0.95, cy, '(B, 256)')
    y = cy - 0.23

    # head
    arrow(ax, 0, y, 0, y - 0.3)
    top = y - 0.3
    y = stack(ax, 0, top, [('Linear (64)', LINEAR), ('ReLU', RELU), ('Dropout (0.2)', DROP), ('Linear (1)', LINEAR)], w=SW)
    text(ax, RX, top - 0.75, 'Head', size=12, ha='left')
    text(ax, RX, top - 1.12, r'(B, 256) $\rightarrow$ (B, 1);  16,513 parameters', ha='left', **grey)
    arrow(ax, 0, y, 0, y - GAP)
    text(ax, 0, y - GAP - 0.3, 'Output: one logit per protein', size=13)
    text(ax, 0, y - GAP - 0.7, r'(B,) after squeeze; sigmoid gives P(SP), SP if $>$ 0.5', **grey)
    text(ax, 0, y - GAP - 1.25, 'Trained once on the 7782 training proteins: 328,321 parameters; BCEWithLogits loss, AdamW',
         size=10.5)
    text(ax, 0, y - GAP - 1.62, 'learning rate 0.001, weight decay 0.01, batch size 32, 6 epochs, seed 0', size=10.5)

    # legend
    ly = y - GAP - 2.5
    xlim = (X0 - 0.2, row_right + 0.5)
    text(ax, sum(xlim) / 2, ly, 'Legend', size=13)
    cols = [-8.9, -4.6, -0.3, 3.7, 7.6]
    rows = [ly - 0.75, ly - 1.45, ly - 2.15]
    swatches = [('Conv1D', CONV), ('LayerNorm', NORM), ('ReLU / GELU', RELU), ('Dropout', DROP), ('Linear', LINEAR),
                ('ESM-2 (frozen)', ESM), ('Last ESM-2 layer', ESM_LAST), ('Self-attention', ATTN), ('Global pool', POOL)]
    for i, (name, color) in enumerate(swatches):
        x, yl = cols[i % 5], rows[i // 5]
        ax.add_patch(Rectangle((x - 0.35, yl - 0.17), 0.7, 0.34, facecolor=color, edgecolor='none'))
        text(ax, x + 0.55, yl, name, ha='left')
    x0, x1, x2, x3, x4 = cols
    concat(ax, x4, rows[1], s=0.5, label=False)
    text(ax, x4 + 0.55, rows[1], 'Concat', ha='left')
    product(ax, x0, rows[2], r=0.17)
    text(ax, x0 + 0.55, rows[2], 'Mask product', ha='left')
    residual_sum(ax, x1, rows[2], r=0.17)
    text(ax, x1 + 0.55, rows[2], 'Residual sum', ha='left')
    arrow(ax, x2 - 0.25, rows[2], x2 + 0.4, rows[2], dashed=True)
    text(ax, x2 + 0.55, rows[2], 'Mask path', ha='left')
    ax.add_patch(FancyBboxPatch((x3 - 0.35, rows[2] - 0.17), 0.7, 0.34, boxstyle='round,pad=0,rounding_size=0.08',
                                facecolor=LAYER_FILL, edgecolor=LAYER_EDGE, lw=1.3))
    text(ax, x3 + 0.55, rows[2], 'Inside of a layer', ha='left')

    save(fig, ax, HERE / 'esm' / 'esm_detailed_architecture.png', xlim, (rows[2] - 0.5, 4.15 + 1.55 + 0.3))


def overview():
    """The four final models side by side, for the main README: input, model, score and test MCC of each."""
    fig, ax = plt.subplots()
    grey = dict(size=9.5, color=NOTE)
    models = [
        ('von Heijne', 'position weight matrix',
         [('Sliding window', 'first 90 residues, 15 at a time', INPUT),
          (r'PSWM: 15 $\times$ 20 weights', 'log-odds against Swiss-Prot', CONV),
          ('Best window score', r'SP if $\geq$ 9.27', POOL)], '0.677'),
        ('SVM', 'kernel method on features',
         [('37 features', 'AAindex profiles, composition', INPUT),
          ('SVM, RBF kernel', r'top 35 features;  $C$ = 4, $\gamma$ = 0.0143', LINEAR),
          ('Decision function', r'SP if $>$ 0', POOL)], '0.894'),
        ('CNN', 'deep learning on the sequence',
         [('One-hot sequence', r'120 $\times$ 20, padding masked', INPUT),
          ('2 convolutional blocks', 'dense head;  45,585 parameters', CONV),
          ('P(SP)', r'SP if $\geq$ 0.5', POOL)], '0.913'),
        ('ESM-2', 'protein language model + CNN',
         [('ESM-2 650M, frozen', r'layer 33:  100 $\times$ 1280', ESM),
          ('1 convolutional block', 'dense head;  328,321 parameters', CONV),
          ('P(SP)', r'SP if $>$ 0.5', POOL)], '0.967'),
    ]
    pitch, bw, bh = 4.6, 3.9, 0.85
    for i, (name, kind, boxes, mcc) in enumerate(models):
        x = i * pitch
        ax.add_patch(FancyBboxPatch((x - pitch / 2 + 0.12, -5.1), pitch - 0.24, 5.55, boxstyle='round,pad=0,rounding_size=0.15',
                                    fill=False, edgecolor='#cfcfcf', lw=1.1))
        text(ax, x, 0, name, size=14)
        text(ax, x, -0.4, kind, **grey)
        y = -0.6
        for label, detail, color in boxes:
            arrow(ax, x, y, x, y - 0.35)
            top = y - 0.35
            stack(ax, x, top, [('', color)], w=bw, h=bh)
            text(ax, x, top - 0.27, label)
            text(ax, x, top - 0.6, detail, size=9.5, color='#404040')   # darker than NOTE: readable on the coloured boxes
            y = top - bh
        text(ax, x, y - 0.42, f'Test MCC {mcc}', size=12.5)
    save(fig, ax, HERE / 'models_overview.png', (-pitch / 2, 3.5 * pitch), (-5.2, 0.55))


if __name__ == '__main__':
    overview()
    von_heijne()
    svm()
    cnn()
    cnn_detailed()
    esm()
    esm_detailed()
