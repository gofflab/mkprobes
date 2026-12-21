# Order a test suite for a new species

A full panel is the wrong first experiment in a new species. It is ordered as
an array-synthesised pool that has to be amplified and digested before use, and
its targets are decoded combinatorially, so when nothing lights up there are
many places to look. A **test suite** is the small panel for working out the
chemistry first: a handful of targets, ordered from IDT ready to use, each read
with a single readout probe.

It reuses everything you set up for the species. The dataset is the same, the
targets go through `run-panel` like any others, and the probes are the same
molecules a full pool would give you.

## What makes it a test suite

- **One bit per target.** Each target still carries three readouts on every
  padlock, as in a full panel, but no readout is shared between targets. One
  readout probe therefore identifies one target, with nothing to decode. The
  other two readouts on each padlock are spares.
- **Working probes, ordered directly.** The splint and padlock are the
  sequences the KpnI/BamHI digest releases from an amplified pool, base for
  base. Nothing has to be amplified or cut. The padlock is ordered with a 5'
  phosphate (`/5Phos/`), which ligation needs and which the digest would
  otherwise have left.
- **Readout probes chosen with the probes.** One readout per target, with dyes
  assigned so that no two targets imaged in the same round share a channel.

With 49 readouts and three per target, a test suite holds at most 16 targets.

## 1. Write the codebook and manifest

List the transcripts to test, one per line, exactly as `convert-to-transcripts`
writes them. Pick targets you can judge by eye: abundant, and with a known
pattern.

```bash
mkprobes test-suite init trial -g trial_targets.tss.txt --like panel_a/manifest.json
```

`--like` copies the species and the `design` block from a manifest you have
already tuned for this species, so the test probes are designed under the same
settings as the panel will be. Without one, give `--species`.

This writes `trial/codebook.json` and `trial/manifest.json`, and prints the
readouts each target received. Targets take consecutive triplets of the
readout order, in the order listed.

| Option | What it does |
| --- | --- |
| `--n-probes` | probe pairs to order per target (default 16) |
| `--offset` | bit position the readouts start at; raise it to keep clear of readouts in use elsewhere |
| `--bcidx` | header/footer pair to build against; it sets a few bases at the probe ends |

## 2. Design the probes

Nothing here is specific to a test suite:

```bash
mkprobes run-panel /path/to/dataset trial/codebook.json
```

See {doc}`design_probes`.

## 3. Write the order

```bash
mkprobes test-suite order trial/manifest.json --skip-repeatmasker
```

RepeatMasker is handled as in `assemble gen`: pass `--rm-species <taxon>` to
run it, or `--skip-repeatmasker`.

| Option | What it does |
| --- | --- |
| `--dyes` | dyes the readout probes cycle through, in channel order (default `AF488,Cy3,Cy5`) |
| `--dye-end` | which end of the readout probe carries the dye, `5` (default) or `3` |
| `--pooling` | `gene` (default): one oPool per target. `split`: separate splint and padlock oPools, for titrating one against the other |
| `--scale`, `--purification` | written into the readout order sheet (default `100nm`, `HPLC`) |

Known dyes are `AF488`, `AF546`, `AF647`, `ATTO565`, `Cy3` and `Cy5`. For any
other, give its IDT modification code: `--dyes "AF488,Mine=/5ATTO590N/"`.

## What you get

Under `trial/testsuite/`:

| File | What it is |
| --- | --- |
| `<name>_opools.csv` | **the probe order**: `Pool name`, `Sequence`, in IDT's oPool upload layout |
| `<name>_readouts_idt.csv` | **the readout probe order**: `Name`, `Sequence` (with the dye code), `Scale`, `Purification` |
| `<name>_plan.csv` | the experiment at a glance: target, imaging round, dye, readout, spare readouts, probe pairs |
| `<name>_probes.parquet` | every pair, with target and bits |
| `<name>.provenance.json` | version, codebook hash, dyes, and the readout chosen for each target |

A plan for four targets and three dyes reads:

```text
target      round  dye    readout_bit  readout_name  spare_bits  n_pairs
Och.958.1   1      AF488  1            RS0015        9 17        16
Och.687.1   1      Cy3    10           RS0763        2 18        16
Och.576.10  1      Cy5    19           RS4070        3 11        16
Och.123.1   2      AF488  4            RS0332        12 20       16
```

Targets fill imaging rounds in the order listed, as many per round as there
are dyes. With three dyes, each readout takes the channel a full panel images
it in (readouts 1 to 8, 9 to 16, and 17 to 24), so the readout probes you buy
for the test are the ones the panel will use.

The readout probe carries the readout sequence as the table lists it, which is
also what the ordered padlock carries: rolling-circle amplification copies the
padlock, so the amplicon presents the complement.

## Checks made before anything is written

`order` refuses to write an order it cannot stand behind:

- the codebook must give every target readouts of its own, so a codebook from
  `make-codebook` is rejected;
- every splint must template both ends of its padlock, checked on the working
  probes themselves;
- every padlock must carry its own target's three readouts and no other from
  the table, on either strand;
- every target in the codebook must have probes.

A target with fewer pairs than `--n-probes` is ordered with what it has, and
named in a warning.

## Before you send it

- Padlocks are about 107 nt and splints about 50 nt. Confirm that oPools
  accept `/5Phos/` at your chosen scale, and that the dye codes match IDT's
  current catalogue; `mkprobes` cannot check either.
- Dye-labelled oligos need HPLC purification, which the readout sheet requests.
- The spare readouts in the plan need no new padlocks. To read a target on a
  second bit, order that readout probe alone.
