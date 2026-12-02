# MultiVI — four slides

One figure per idea, notes under each. The figure on slide 1 is your `workflow.png` layout, extended through
imputation to the GRN so the whole path is visible in one picture. Symbols are defined once, on slide 1, and
not repeated.

Reference material, not for the slides: `docs/multivi-encoder-decoder-explained.md` (exact math, every shape,
what each matrix means) and `docs/multivi-architecture-and-scaling.md` (complexity, measurements).

---

## Slide 1 — How it works

```
                    RNA                                ATAC
             Nr x G                            Na x P
       ┌────────────────┐                 ┌─────────────────┐
       │ RNA counts     │                 │ ATAC counts     │
       └────────┬───────┘                 └────────┬────────┘
                │ x_r                              │ x_a
       ┌────────▼───────┐                 ┌────────▼────────┐
       │ RNA encoder    │                 │ ATAC encoder    │
       │ G → 128 → 30   │                 │ P → 128 → 30    │
       └───┬────────┬───┘                 └───┬─────────┬───┘
           │        │ mu_R, v_R ❶             │         │ mu_A, v_A ❶
           │        └────────────┬────────────┘         │
           │          ┌──────────▼──────────────┐       │
           │          │ Posterior fusion        │       │
           │          │ masked weighted mean    │  masks m_R, m_A · weights w
           │          └──────────┬──────────────┘       │
           │          ┌──────────▼──────────────┐       │
           │          │ Latent space H ❷        │  (Nr+Na) x 30
           │          └─────┬──────────────┬────┘  ← integration output
           │      ┌─────────▼──────┐  ┌────▼──────────────┐
           │      │ RNA decoder    │  │ ATAC decoder      │
           │      │ 30 → 128 → G   │  │ 30 → 128 → P      │
           │      └─────────┬──────┘  └────┬──────────────┘
           │                │ px_scale ❸    │ p ❹
           │      ┌─────────▼───────────┐   │
           │      │ imputed matrix      │   │
           │      │ G x Na, log1p(1e4·) │   │
           │      └─────────┬───────────┘   │
           │      ┌─────────▼───────────┐   │
           │      │ stack + measured RNA│   │
           │      │ (Nr+Na) x G         │   │
           │      └─────────┬───────────┘   │
           │      ┌─────────▼───────────┐   │
           │      │ GRNBoost2           │   │
           │      └─────────────────────┘   │
           │                                │
           ▼ x_R (the data)                 ▼ p (the prediction)
  ┌──────────────────────────────────────────────────────────┐
  │ LOSS   (training only)   one scalar per cell              │
  │  ❶ Jeffreys : mu_R,v_R ↔ mu_A,v_A         paired only     │
  │  ❷ KL       : H ↔ N(0,1)                                 │
  │  ❸ recon_R  : px_scale × l  vs  x_R                       │
  │  ❹ recon_A  : p × l × r     vs  (x_A > 0)                 │
  └───────────────────────────┬──────────────────────────────┘
                              ┊
                              ▲  gradient step  (dashed, upward, training only)
                              ┊  → every weight: both encoders, w, both decoders
```

### How to read this figure (speaker notes, in order)

1. **We start with two count matrices.** RNA counts, `Nr x G` = 11,000 x 36,601. ATAC counts, `Na x P` =
   11,000 x 89,796. Both are sparse — most entries are zero — and a cell that was assayed only one way simply
   has zeros in the other matrix.

2. **Each matrix goes into its own encoder.** The RNA encoder is two matrix multiplies with a nonlinearity
   between them, `G → 128 → 128`, ending in two small heads that produce 30 numbers for the mean (`mu_R`) and
   30 for the variance (`v_R`). The ATAC encoder does the same with its own weights, `P → 128 → 128 → 30`.
   Each encoder sees only its own modality and nothing else.

3. **Both sets of 30 numbers go into the posterior fusion.** It computes a masked weighted mean: the weights
   come from a softmax that is forced to zero for whichever modality a cell lacks. So a cell with both gets a
   blend, and a cell with one keeps that one unchanged. Output: `mu` and `v`, 30 numbers each per cell.

4. **One sample is drawn per cell:** `z = mu + sqrt(v) * noise`. That `z` is the latent space `H`,
   `(Nr + Na) x 30` — one row per cell. **This is the integration output**; everything downstream reads it.

5. **`H` goes into the RNA decoder:** `30 → 128 → 128 → 36,601`, ending in a softmax over genes. The output
   `px_scale` says, for each cell, what fraction of its reads should go to each gene. It is a proportion, so it
   is comparable across cells regardless of depth.

6. **To score it, multiply by the cell's library size.** `rate = exp(l) * px_scale` gives expected counts, which
   are compared with the observed RNA counts (that is `recon_R`). The ATAC decoder does the same job on its own
   side: `30 → 128 → 128 → 89,796` probabilities `p`, compared with the binarised peaks (that is `recon_A`).

7. **For a cell with only ATAC there is no RNA to compare against — but the RNA decoder still runs on its
   `z`.** That row of `px_scale` *is* the imputation. No neighbours, no reference lookup, no separate
   algorithm: same weights, one forward pass. `log1p(1e4 * px_scale)` becomes one column of the `G x Na`
   imputed matrix.

8. **The loss adds four numbers per cell:** RNA reconstruction, ATAC reconstruction, a KL term that keeps `H`
   tidy, and the Jeffreys term, which on cells that have *both* modalities pulls `mu_R` toward `mu_A` so the
   two encoders agree. Gradients flow back, every weight moves slightly, and the whole thing repeats 86 times
   per epoch for up to 200 epochs.

9. **After training, only the right-hand path is used:** the imputed `G x Na` block is stacked under the
   measured RNA rows to make `(Nr + Na) x G`, and that matrix goes into GRNBoost2.

### Wiring key — three arrow types, three meanings

| arrow | direction | carries |
|---|---|---|
| solid `▼` between boxes | down | data: counts → belief → `z` → parameters → matrix → network |
| solid `▼` into LOSS | down | the loss **reads** a value (the four taps ❶-❹) |
| dashed `▲` out of LOSS | **up** | the **gradient**, once per minibatch, into every weight |

The two long rails are both reads, and both go down: the **far-left rail** carries `x_R` from the counts box to
the loss (so `recon_R` can compare), the **far-right rail** carries `p` from the ATAC decoder to the loss (so
`recon_A` can compare). Neither rail continues upward past the loss.

So to your question: **no, `p` does not travel back up to the encoder.** `p` goes *down* into the loss, full
stop. The encoder is affected by `p` only through the dashed arrow — the gradient of the loss with respect to
the ATAC encoder's weights, which flows through `z`:

```
LOSS → ∂L/∂mu_A → ∂L/∂W_ATAC          (data never moves; only weights do)
```

That is the difference between the two arrows. One carries a value forward and stops; the other carries a
correction backward and changes a number on disk (in memory, really). Nothing in the forward pass ever runs
right to left or bottom to top.

### Legend — the only place symbols are defined

| symbol | value here | what it is |
|---|---|---|
| `Nr`, `Na` | 11,000 each | RNA cells, ATAC cells |
| `G`, `P` | 36,601 / 89,796 | genes, peaks |
| `B` in your figure | 30 | latent width (code: `n_latent`; called `L` in the reference docs) |
| `H` | `(Nr+Na) x 30` | the latent matrix: one row per cell |
| `x_r`, `x_a` | `Nr x G`, `Na x P` | raw counts, sparse, mostly zero |
| `m_R`, `m_A` | one per cell | mask = `rowsum(counts) > 0`, computed not supplied |
| `mu`, `v` | `N x 30` each | one encoder's best guess and its variance, per coordinate |
| `w` | 2 numbers, or `N x 2` | how much each modality is trusted (`equal` default) |
| `z` | `N x 30` | the sampled position; `z = mu + sqrt(v)·eps` |
| `l` | one per cell | library size (depth); the decoder's **second** input |
| `px_scale` | `N x G` | per-cell proportions over genes, sum to 1 — the imputed expression |
| `theta`, `pi` | `G`, `N x G` | per-gene dispersion, per-entry dropout (ZINB is the default) |
| `p` | `N x P` | per-peak openness probability |

### Notes

- Three things are **not boxes** but decide the behaviour: the masks (which modality a cell has), the weights
  `w` (how the two beliefs are mixed), and the Jeffreys term (which forces the two encoders to agree).
- The ATAC decoder is drawn but its output is never used downstream: it exists so the model can reconstruct
  peaks during training. The imputed expression comes from the RNA decoder only.
- Imputation is not a separate step. An ATAC-only cell walks in at "ATAC counts" and walks out of the RNA
  decoder as expression — same weights, one forward pass, no neighbours, no reference lookup.

*Say this:* "Two funnels into one 30-number bottleneck, one funnel out to expression. The bottleneck is the
integration; the funnel on the right is the imputation."

---

## Slide 2 — What depends on what

```
  RNA counts ─▶ RNA encoder ─▶ mu_R, v_R ─┐
                                          ├─▶ fusion ─▶ H ─┬─▶ RNA decoder ─▶ px_scale ─▶ imputed
  ATAC counts ─▶ ATAC encoder ─▶ mu_A, v_A ┘                │
                                                            └─▶ ATAC decoder ─▶ p
                    ▲                                                  │
                    └───── gradients ◀── loss ◀── data + masks ◀───────┘
                                          ▲
                            Jeffreys ─────┘  compares mu_R with mu_A directly,
                                             not through H
```

| box | does | needs | emits |
|---|---|---|---|
| RNA encoder | counts → position + uncertainty | RNA counts only | `mu_R`, `v_R` |
| ATAC encoder | same, from peaks | ATAC counts only | `mu_A`, `v_A` |
| fusion | one position from two beliefs; ignores what a cell lacks | both beliefs, masks, `w` | `H` |
| RNA decoder | position → expression distribution | `H` **and** library size `l` | `px_scale`, `theta`, `pi` |
| ATAC decoder | position → openness distribution | `H` **and** library size `l` | `p` |
| loss | scores predictions; pushes gradients back | data, masks, both beliefs | one scalar |

Four bullets:

- **Data one way, gradients the other.** Every box is coupled during training even where it is not coupled at
  run time: changing one weight moves every upstream weight on the next step.
- **Jeffreys bypasses `H`.** It compares `mu_R` with `mu_A` for the same cell. It is the only term tying the
  two halves together — with no co-assayed cells it is identically zero (FOSCTTM 0.43 vs 0.003).
- **Each encoder sees one modality and nothing else.** That is what lets RNA-only and ATAC-only cells live in
  the same model.
- **The decoders take two inputs**: the position (`H`) and the depth (`l`). `rate = exp(l) · px_scale` is what
  separates "more reads" from "more biology".

### Is the decoder dependent on the encoder?

| sense | dependent? | why |
|---|---|---|
| parameters | **no** | `p(x | H)` is a fixed function with its own weights; feed it any 30-vector and it answers |
| training | **yes, circularly** | it only ever saw positions the encoder produced, so it is tuned to that distribution |
| run time | **sequential, not dependent** | encoder → `H` → decoder is a pipeline, not a shared parameter set |

Consequence worth one line on the slide: **same shape, different space.** Both this pipeline and scSAGA write
`joint_embedding_H.npy` at `N x 30`; a MultiVI decoder has never seen a scSAGA `H`. Never mix them.

*Say this:* "The decoder doesn't depend on the encoder — it depends on the space the encoder makes, and that
space belongs to the pair."

---

## Slide 3 — Does it scale to 10^6 cells?

Two ceilings, not one. Mark both on slide 1 if you circle anything.

| ceiling | what it is | at 1M cells | lever |
|---|---|---|---|
| peak matrix (box 2) | the only object that cannot be dense | `1M x 250k x 4 B` = 1 TB dense; 20 GB at 1% non-zero | intersect or cap peaks: 1:1 on params, FLOPs and bytes |
| Jeffreys term (in the loss) | the only `B x B` object in the model | 2 MB at `B=128`, 2 GB at `B=4096` | caps batch size at ~1,024-2,048 on 80 GB |

Supporting numbers:

```
parameters          58.4 M now (5hG + 3hP)  ->  120.3 M at 250k peaks
per-cell cost       1.6 ms/cell/epoch (measured, 8 CPU threads)
one fit, 200 epochs 58 min at 11k cells  ->  44 h at 1M cells on CPU, ~1 h on a GPU
decoded matrix      1.6 GB at 11k cells   ->  146 GB at 1M cells
N x N objects       none, anywhere in the model
```

- **Not the bottleneck:** the model (58M parameters, 0.9 GB with Adam) or the fusion (elementwise on
  `B x 30`, about five orders of magnitude cheaper than an encoder GEMM).
- **The bottleneck at 10^4-10^5** is compute, and peaks are the cost knob: `3hP` is 59% of the model at
  today's 89,796 peaks, 80% at 250k.
- **No published MultiVI result exceeds 89,655 cells.** The ">1 million" line is the scvi-tools docs page,
  not a benchmark. The 10^6 claim is architecture plus measured per-cell cost.

*Say this:* "Memory and per-cell cost are set by the peak matrix; the batch size you would raise to absorb
that is capped by the quadratic alignment term. The two ceilings are coupled."

---

## Slide 4 — What the 11k run showed

- **Integration: MultiVI wins.** FOSCTTM 0.008 vs 0.241 (random 0.5). Caveat: MultiVI's number compares two
  encoder outputs of the same cell, scSAGA's compares two independently placed rows — the easier test by a
  margin, not a pure 30x.
- **Imputation: both fail the mean control.** MSE 0.172 (MultiVI) / 0.124 (scSAGA) vs control 0.097. scSAGA's
  MSE *equals* its control, so it carries no cell-specific signal; MultiVI is 22.5x over-dense with a 0.336 sd
  gene-mean shift.
- **GRN: at the noise floor.** AUPRC 0.006 / 0.010 against prevalence 0.005 / 0.006; hub overlap 0.000 for
  both; MultiVI's early precision 0.000. scSAGA wins every precision metric, MultiVI is only more seed-stable
  (0.546 vs 0.405).
- **The pattern:** better latent does not mean better network. The step that decides the GRN is imputation
  density and marginals, not latent quality.
- **Blocker:** 12 metrics are `n/a` for want of `labels.txt`. Nothing biological is verified yet.

*Next:* add labels, then the 4-config ablation in `report_extrapolated.md`.
