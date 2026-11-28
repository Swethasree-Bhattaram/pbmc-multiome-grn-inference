# MultiVI: exact mechanics — every matrix, its shape, its math, and its meaning

Companion to `workflow.png`. Three questions this answers for every step:

1. **What goes in and what comes out** — input and output dimensions, symbolically and numerically.
2. **Where the matrix comes from** — how its shape is determined, how its numbers are initialised and learned.
3. **What it tells you** — how to read it once the model is trained.

Verified against `scvi-tools 1.4.2`, `scvi/module/_multivae.py` and `scvi/nn/_base_components.py`, and against
the paper (Ashuach et al., *Nature Methods* 2023). Numbers are for your run: `G = 36,601` genes,
`P = 89,796` peaks, `H = 128` hidden, `L = 30` latent, minibatch `B = 128`.

---

## 1. What a cell is, numerically

The dataloader hands the model **one row per cell, of width `G + P = 126,397`**: the first 36,601 entries are
gene counts, the last 89,796 are peak counts. A cell that has only RNA has zeros in the peak half, and vice
versa. The model then cuts the row in two (`_multivae.py:826-835`):

```python
x_rna  = x[:, :G]                  # B x 36,601
x_atac = x[:, G:G + P]             # B x 89,796
```

and derives the masks itself:

```python
mask_expr = x_rna.sum(1) > 0       # B   bool
mask_acc  = x_atac.sum(1) > 0      # B   bool
```

So "unpaired" is not a mode you switch on. It is a property of the row: zeros in one half, and the mask
follows. Everything downstream is conditioned on those two boolean vectors.

---

## 2. Every matrix in the model

### 2.1 The rule that fixes every shape

Every weight matrix is a `nn.Linear(in_features, out_features)`, so its shape is forced by what it sits
between. Nothing is chosen by hand. The model is:

```
          G ──▶ H ──▶ H ──▶ 2L          (RNA encoder)
          P ──▶ H ──▶ H ──▶ 2L          (ATAC encoder)
          G ──▶ H ──▶ H ──▶ 1           (RNA library encoder)
          P ──▶ H ──▶ H ──▶ 1           (ATAC library encoder)
          L ──▶ H ──▶ H ──▶ G           (RNA decoder, three times)
          L ──▶ H ──▶ H ──▶ P           (ATAC decoder)
```

Three details of the layer itself matter for the arithmetic and for reading the model:

- layer order inside every block is **Linear -> LayerNorm -> LeakyReLU -> Dropout(0.1)**;
- the LayerNorm is **parameter-free** (`elementwise_affine=False`), so it adds no weights;
- `LeakyReLU` with the default negative slope 0.01, not ReLU.

### 2.2 Inventory

| # | matrix / vector | shape | count | role |
|---|---|---|---|---|
| 1 | `W1_R` | `H x G` = 128 x 36,601 | 4,684,928 | first RNA projection |
| 2 | `b1_R` | `H` | 128 | |
| 3 | `W2_R` | `H x H` | 16,384 | second RNA projection |
| 4 | `b2_R` | `H` | 128 | |
| 5 | `W_mu_R` | `L x H` = 30 x 128 | 3,840 | latent **mean** |
| 6 | `b_mu_R` | `L` | 30 | |
| 7 | `W_v_R` | `L x H` | 3,840 | latent **log-variance** |
| 8 | `b_v_R` | `L` | 30 | |
| 9 | `W1_l_R`, `W2_l_R`, `w_l_R` | `H x G`, `H x H`, `1 x H` | 4,701,568 + 129 | RNA library size |
| 10 | `W1_A`, `b1_A` | `H x P` = 128 x 89,796 | 11,493,888 + 128 | first ATAC projection |
| 11 | `W2_A`, `b2_A` | `H x H` | 16,384 + 128 | |
| 12 | `W_mu_A`, `W_v_A`, biases | `L x H` each | 7,740 | ATAC posterior |
| 13 | `W1_l_A`, `W2_l_A`, `w_l_A` | `H x P`, `H x H`, `1 x H` | 11,494,016 + 16,512 + 129 | ATAC library size |
| 14 | `W1_D_R`, `b1_D_R` | `H x L` = 128 x 30 | 3,840 + 128 | decoder first layer |
| 15 | `W2_D_R`, `b2_D_R` | `H x H` | 16,384 + 128 | |
| 16 | `W_s` | `G x H` = 36,601 x 128 | 4,684,928 (+36,601 bias) | **expression proportions** (softmax) |
| 17 | `W_t` | `G x H` | 4,684,928 + 36,601 | **dispersion** (exp) |
| 18 | `W_d` | `G x H` | 4,684,928 + 36,601 | **dropout logits** |
| 19 | `W1_D_A`, `W2_D_A` | `H x L`, `H x H` | 20,480 | ATAC decoder trunk |
| 20 | `W_p` | `P x H` = 89,796 x 128 | 11,493,888 + 89,796 | **peak probabilities** (sigmoid) |
| 21 | `px_r` | `G` | 36,601 | per-gene log inverse dispersion |
| 22 | `region_factors` | `P` | 89,796 | per-peak accessibility prior |
| 23 | protein stubs | — | 85,948 | unused (0 proteins) |

### 2.3 The arithmetic, to the digit

```
RNA encoder       (36,601x128 + 128) + (128x128 + 128) + 2x(128x30 + 30)
                = 4,685,056 + 16,512 + 7,740                     =  4,709,308
RNA lib encoder   4,685,056 + 16,512 + (128x1 + 1)                 =  4,701,697
RNA decoder       (30x128 + 128) + (128x128 + 128) + 3x(128x36,601 + 36,601)
                = 3,968 + 16,512 + 3 x 4,721,529                 = 14,185,067
ATAC encoder      (89,796x128 + 128) + 16,512 + 7,740               = 11,518,268
ATAC lib encoder  11,494,016 + 16,512 + 129                        = 11,510,657
ATAC decoder      (30x128 + 128) + 16,512 + (128x89,796 + 89,796)   = 11,604,164
per-gene dispersion                                                =     36,601
per-peak region factors                                            =     89,796
protein stubs                                                      =     85,948
                                                                   ------------
total                                                              = 58,441,506
```

Every line matches the measured module counts exactly. Two consequences are visible in the arithmetic:

- **`3x` on the RNA decoder**: three output heads (proportions, dispersion, dropout) each need their own
  `128 x 36,601` matrix. That is why 36,601 genes cost 14.2M while 89,796 peaks cost only 11.6M.
- **The first layer of the ATAC encoder is 11.5M numbers** — 20% of the entire model in a single matrix,
  because it must compress 89,796 measurements into 128.

### 2.4 How the numbers get in there

**Initialisation.** PyTorch defaults, applied by `nn.Linear`:

```
W ~ Uniform( -1/sqrt(fan_in), +1/sqrt(fan_in) )        # Kaiming uniform, a = sqrt(5)
b ~ Uniform( -1/sqrt(fan_in), +1/sqrt(fan_in) )
px_r        = randn(G)          # log-dispersion, near 0 -> theta near 1
region_factors = zeros(P)       # sigmoid(0) = 0.5 for every peak at step 0
```

**Update rule.** Adam, with scvi-tools' defaults:

```
optimiser        torch.optim.Adam
lr               1e-3
eps              0.01          (not PyTorch's 1e-8 -- scvi raises it for stability)
weight_decay     1e-6
betas            (0.9, 0.999)   (PyTorch default)

m_t = 0.9 m_{t-1} + 0.1 g_t
v_t = 0.999 v_{t-1} + 0.001 g_t^2
theta_t = theta_{t-1} - lr * m_t / (sqrt(v_t) + eps)
```

**Loop.** `batch_size = 128`, `drop_last = False`, so 11,000 cells are 86 gradient steps per epoch
(85 full batches + one of 120). 200 epochs max, early stopping on the validation ELBO. Every one of the
58.4M numbers above is touched by all 86 steps of every epoch; nothing is solved in closed form.

---

## 3. The forward pass, tensor by tensor

`B = 128` in the "shape" column means 128 cells in one minibatch.

| step | operation | input | output | at B=128 |
|---|---|---|---|---|
| 1 | slice the row | `x` (B x 126,397) | `x_R`, `x_A` | 128x36,601, 128x89,796 |
| 2 | masks | `x_R`, `x_A` | `m_R`, `m_A` | 128, 128 (bool) |
| 3 | RNA layer 1 | `x_R` | `u1 = W1_R x_R^T + b1_R` | 128x128 |
| 4 | norm+act | `u1` | `h1 = dropout(LN(LReLU(u1)))` | 128x128 |
| 5 | RNA layer 2 | `h1` | `h2` | 128x128 |
| 6 | mean head | `h2` | `mu_R = W_mu h2 + b_mu` | 128x30 |
| 7 | variance head | `h2` | `v_R = exp(W_v h2 + b_v)` | 128x30 |
| 8 | library head | `x_R` | `l_R` | 128x1 |
| 9-14 | same for ATAC | `x_A` | `mu_A`, `v_A`, `l_A` | 128x30, 128x30, 128x1 |
| 15 | weights | `w`, `m_R`, `m_A` | `W_R = masked_softmax(...)` | 128x2 |
| 16 | fuse means | `mu_R`, `mu_A` | `mu` | 128x30 |
| 17 | fuse variances | `v_R`, `v_A` | `v` | 128x30 |
| 18 | sample | `mu`, `v` | `z = mu + sqrt(v) * eps` | 128x30 |
| 19 | decoder trunk | `z` | `hd` | 128x128 |
| 20 | proportions | `hd` | `px_scale = softmax(W_s hd + b_s)` | 128x36,601 |
| 21 | rate | `px_scale`, `l_R` | `rate = exp(l_R) * px_scale` | 128x36,601 |
| 22 | dispersion | `hd` | `theta = exp(W_t hd + b_t)` | 128x36,601 |
| 23 | dropout | `hd` | `pi = W_d hd + b_d` | 128x36,601 |
| 24 | ATAC decoder | `z` | `p = sigmoid(W_p hd_A + b_p)` | 128x89,796 |
| 25 | loss | all of the above + data | scalar | 1 |

Forward cost per minibatch, in multiply-accumulates (dominant terms only):

```
RNA encoder layer 1     128 x 128 x 36,601  =   600 M
ATAC encoder layer 1    128 x 128 x 89,796  = 1,471 M
ATAC decoder output     128 x 89,796 x 128  = 1,471 M
RNA decoder, 3 heads    3 x 128 x 36,601 x 128 = 1,799 M
                                        total ~5.4 G MACs forward, ~16 G with backward
```

Per epoch: ~86 x 16 G = 1.4 T MACs at 11,000 cells. That is the number that scales with cells x features x epochs.

---

## 4. The exact math

### 4.1 Notation

`x^R ∈ N^BxG` gene counts, `x^A ∈ N^BxP` peak counts, `m_R, m_A ∈ {0,1}^B` masks, `H = 128`, `L = 30`.

### 4.2 LeakyReLU, LayerNorm, dropout (used everywhere)

```
LeakyReLU(u) = u            if u > 0
             = 0.01 u       otherwise

LN(u)  = (u - mean(u)) / sqrt(var(u) + 1e-5)      # per row, no learnable scale/shift

dropout(u) = u * Bernoulli(1 - 0.1) / 0.9          # training only
```

### 4.3 Encoder (two layers, then two heads)

```
u1 = W1 x^T + b1                    W1: H x G            ->  B x H
h1 = dropout( LN( LeakyReLU(u1) ) )
u2 = W2 h1 + b2                    W2: H x H            ->  B x H
h2 = dropout( LN( LeakyReLU(u2) ) )

mu  = W_mu h2 + b_mu               W_mu: L x H          ->  B x L
v   = exp( W_v h2 + b_v )          W_v:  L x H          ->  B x L     (a variance)
```

`exp` is what makes `v` positive without a constraint. The encoder emits a **variance**, not a standard
deviation.

Library size, from the same input through its own two layers (`LibrarySizeEncoder`,
`_multivae.py:24-55`) — note the output activation is LeakyReLU, not softplus, so `l` may be negative and
`exp(l)` is a size factor around 1:

```
h2_l = FCLayers(x)                 H x G then H x H      ->  B x H
l    = LeakyReLU( w_l h2_l + b_l )                       ->  B x 1
size = exp(l)                                            ->  B x 1
```

### 4.4 Sampling (reparameterisation)

```
eps ~ Normal(0, I)                 B x L
z   = mu + sqrt(v) * eps           B x L
```

The randomness is additive and outside the network, so `dLoss/dmu` and `dLoss/dv` are ordinary gradients.

### 4.5 Fusion

```
masked_softmax:  W_i = m_i * exp(w_i) / sum_j ( m_j * exp(w_j) )

mu  = sum_m W_m * mu_m             B x L
v   = sum_m sqrt(W_m) * v_m        B x L
```

`w = (0.5, 0.5)` by default (`equal`), two learned scalars (`universal`), or an `N x 2` learned table
(`cell`). Because `m_i` multiplies the numerator, an absent modality gets exactly zero weight and the
present one renormalises to 1.

### 4.6 RNA decoder

```
hd       = dropout( LN( LeakyReLU( W2_D h_d1 + b2_D ) ) ),  h_d1 = W1_D z + b1_D      B x H
px_scale = softmax( W_s hd + b_s )        over the G axis    B x G,  sum_g = 1
rate     = exp(l) * px_scale                                 B x G
theta    = exp( px_r )                    px_r is a G-vector  G
pi       = W_d hd + b_d                                      B x G
```

`softmax(a)_g = exp(a_g) / sum_j exp(a_j)`. Because it normalises across genes, `px_scale` is the cell's
**transcriptome composition** — a proportion, comparable between cells regardless of depth. Multiplying by
`exp(l)` restores counts.

Likelihood per cell (default `gene_likelihood="zinb"`, `_multivae.py:902-911`):

```
NB(x; mu, theta) = Gamma(x + theta) / ( Gamma(theta) * Gamma(x + 1) )
                   * ( theta / (theta + mu) )^theta
                   * ( mu / (theta + mu) )^x

pi0 = sigmoid(pi)                                  probability of a technical zero

p(x = 0)   = pi0 + (1 - pi0) * NB(0; mu, theta)
p(x > 0)   = (1 - pi0) * NB(x; mu, theta)

rec_R = - sum_g log p(x_g)
```

`theta` is inverse dispersion: large `theta` -> Poisson-like, small `theta` -> highly over-dispersed.

### 4.7 ATAC decoder

```
hd = dropout( LN( LeakyReLU( W2_D_A z_1 + b2_A ) ) )     B x H
p  = sigmoid( W_p hd + b_p )                              B x P     sigmoid(u)=1/(1+e^-u)
r  = sigmoid(region_factors)                             P

rec_A = - sum_j [ x_j*log(p_j * l * r_j) + (1 - x_j)*log(1 - p_j * l * r_j) ] ,  x_j = 1[count > 0]
```

`region_factors` is a per-peak learned offset: peaks that are open in most cells drift to `r ≈ 1`, closed
peaks to `r ≈ 0`. It lets the model spend its `W_p` capacity on *cell-specific* accessibility instead of
re-learning which peaks are generally open.

### 4.8 The objective

```
L = (1/B) * sum_i [ m_R(i) * rec_R(i) + m_A(i) * rec_A(i) + beta * KL(i) + J(i) ]
```

with `beta = 1` from the first step (scvi applies no KL warmup unless `n_epochs_kl_warmup` is set).

```
KL(i) = 0.5 * sum_k [ mu_ik^2 + v_ik - log(v_ik) - 1 ]
```

```
J(i) = KL( q_R || q_A ) + KL( q_A || q_R )
     = 0.5 * sum_k [ v_R/v_A + v_A/v_R - 2 + (mu_R - mu_A)^2 * (1/v_R + 1/v_A) ]
     computed only where m_R(i) and m_A(i) are both 1
```

Three properties of `J` worth knowing:

- the first part `v_R/v_A + v_A/v_R - 2` is `>= 0` with equality only when `v_R = v_A`, so it pushes the two
  uncertainties together;
- the second part is the squared distance between the means, weighted by the precisions, so it pushes the two
  guesses together *and* is forgiving where both are uncertain;
- with `m_R = 0` or `m_A = 0` the term is skipped entirely — no co-assayed cells means `J ≡ 0`.

### 4.9 What is *not* in the math

No log-normalisation of the input: raw counts go straight into `W1`. No batch norm on the input. No
softmax over cells — every operation is per cell, which is why the model can stream cells in minibatches and
why its cost is linear in cells.

---

## 5. What each matrix tells you

Read this as "after training, what can I legitimately say about this object".

| object | what it tells you | caveat |
|---|---|---|
| `W1_R` (128 x 36,601) | 128 directions in gene space: each row's large entries are genes that co-vary. Probing a row gives a rough "gene program". | rows are not orthogonal, not sparse, and sit under a nonlinear stack — this is not PCA. Use it as a hypothesis generator, not a factorisation. |
| `W_mu_R`, `W_v_R` (30 x 128) | how the 128-dim code is collapsed into 30 coordinates, and how uncertainty is read off it | the 30 coordinates are identified only up to rotation; individual dimensions have no guaranteed meaning. Distances are meaningful, axes are not. |
| `mu_W`, `v` per cell | the cell's coordinates and its confidence | high `v` tracks shallow cells and transitional states; it is a usable per-cell QC |
| `l` per cell | the model's estimate of `log` sequencing depth; `exp(l)` multiplies the decoder's output | should track `log(total counts)`; large disagreement means a cell that is unusual for its depth |
| `px_scale` (B x 36,601) | the cell's transcriptome **composition** — what share of its reads each gene gets, depth-free | this is the imputed expression matrix; it has no zeros and is smooth (22.5x denser than a real row) |
| `theta = exp(px_r)` (G) | per-gene over-dispersion: which genes are noisy | a gene property, not a cell property; learned across all cells |
| `pi` (B x G) | per-cell, per-gene probability that a zero is technical | only used by the ZINB likelihood |
| `p` (B x P) | per-cell probability each peak is open | not used downstream in your pipeline (it is the ATAC reconstruction) |
| `region_factors` (P) | which peaks are open in general — a learned accessibility prior per peak | starts at `sigmoid(0) = 0.5` for every peak, so it is a pure learned quantity |
| `z` (N x 30) | the joint embedding: one row per cell, comparable across modalities | only comparable *within* one trained model; a scSAGA `H` is a different space with the same shape |
| `J` per cell | disagreement between the cell's RNA and ATAC views | a per-cell QC: a doublet or a mislabelled barcode tends to score high |

One more, on the loss: the four terms are **not** on a common scale. `rec_R` is a sum over 36,601 genes,
`rec_A` a sum over 89,796 peaks, `KL` a sum over 30 coordinates. The relative sizes are set by the data, and
the optimiser trades them off implicitly. That is why `beta` is 1 and not tuned: the natural balance already
favours reconstruction, which is what you want.

---

## 6. One cell, end to end, with numbers

An ATAC-only cell:

```
in           89,796 counts, ~2,500 non-zero
encode       W1_A (128 x 89,796): 11.5M MACs -> 128 numbers
             layer 2: 16k MACs -> 128 numbers
             heads: mu (30), v (30)
mask         m_R = 0, so the RNA encoder's output is discarded; W_R = 0 in the fusion
fuse         z = mu_A                                    30 numbers
decode       W1_D_R (128 x 30) -> 128
             W2_D_R (128 x 128) -> 128
             3 heads x (36,601 x 128) = 14.1M MACs -> 3 x 36,601 numbers
out          px_scale: 36,601 proportions summing to 1
export       log1p(1e4 * px_scale) -> one column of the 36,601 x 11,000 imputed matrix
```

The ATAC decoder runs too (in training it must, for `rec_A`), but its output is a `89,796`-long vector of
probabilities that nothing downstream reads.

---

## 7. How to inspect these in practice

```python
model.get_latent_representation()                     # z,        N x 30
model.get_latent_representation(modality="expression")  # mu_R,  N x 30
model.get_latent_representation(modality="accessibility")  # mu_A, N x 30
model.get_normalized_expression(indices=rows)        # px_scale, len(rows) x 36,601
model.module.px_r                                    # G      log-dispersion
model.module.region_factors                          # P      logits; sigmoid for probabilities
model.module.z_decoder_expression.px_scale_decoder   # W_s and b_s
model.module.z_encoder_expression.fc_layers[0][0].weight   # W1_R, 128 x 36,601
```

Two sanity checks that catch most misuse:

- `px_scale.sum(axis=1)` should be 1.0 for every cell (it is a softmax over genes).
- `theta = exp(model.module.px_r)` should be roughly constant across cells and vary across genes; if it varies
  with depth, something is mis-specified.

---

## 8. Where the figure and the code disagree

1. **"Precision weighted average"** -> it is a **masked weighted mean** (`masked_softmax`, then a weighted sum).
   Nothing divides by a variance; the paper agrees (`Z_c = w_A Z_c^A + w_R Z_c^R`).
2. **The arrow from the ATAC decoder to the imputed expression matrix** -> that `G x Na` matrix comes from the
   **RNA decoder** on the ATAC cells' `z`. The ATAC decoder produces `P x Na` probabilities nobody uses.
3. **`n_hidden` default** is `min(128, sqrt(n_features))`, so 128 in practice; it does not grow with peaks.

---

## 9. Glossary

| term | meaning |
|---|---|
| `G`, `P`, `H`, `L`, `B` | genes, peaks, hidden width, latent width, minibatch size |
| `mu`, `v` | per-cell mean and variance of the 30 latent coordinates (from one encoder) |
| `z` | the sampled latent, `mu + sqrt(v) * eps` |
| mask `m` | `rowsum(counts) > 0`; whether a cell has that modality |
| `px_scale` | softmax over genes; the cell's depth-free composition; the imputed expression |
| `rate` | `exp(l) * px_scale`; expected counts |
| `theta` | `exp(px_r)`; per-gene inverse dispersion |
| `pi` | per-cell, per-gene dropout logit |
| `p` | per-peak openness probability |
| `region_factors` | per-peak learned accessibility prior |
| `l` | per-cell library size (depth) |
| KL | penalty pulling `q(z)` toward `Normal(0,1)` |
| Jeffreys | symmetric KL between the two modality posteriors, on co-assayed cells only |
| ELBO | data likelihood minus the penalties; what training maximises |
