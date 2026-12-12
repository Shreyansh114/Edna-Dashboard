"""Generate the bundled demo data (data/reference_db.fasta, data/demo_reads.fasta).

Run:  python -m src.synthetic
The demo is synthetic: marine taxa with simulated amplicon sequences, 3 of which
are deliberately diverged from the reference database so they get flagged as novel.
"""
from __future__ import annotations

from datetime import date, timedelta
from pathlib import Path

import numpy as np

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
SITES = ["Reef_East", "Reef_West", "Harbor_North", "Estuary_South", "Offshore_Buoy"]
START = date(2026, 10, 21)
DAYS = 28

# (Phylum, Class, Order, Family, Genus, Species, reads)
KNOWN = [
    ("Arthropoda", "Copepoda", "Calanoida", "Acartiidae", "Acartia", "Acartia tonsa", 38),
    ("Arthropoda", "Malacostraca", "Decapoda", "Carcinidae", "Carcinus", "Carcinus maenas", 21),
    ("Chordata", "Actinopterygii", "Clupeiformes", "Clupeidae", "Sardina", "Sardina pilchardus", 28),
    ("Chordata", "Actinopterygii", "Clupeiformes", "Engraulidae", "Engraulis", "Engraulis encrasicolus", 22),
    ("Mollusca", "Bivalvia", "Mytilida", "Mytilidae", "Mytilus", "Mytilus edulis", 31),
    ("Mollusca", "Bivalvia", "Ostreida", "Ostreidae", "Magallana", "Magallana gigas", 18),
    ("Cnidaria", "Scyphozoa", "Semaeostomeae", "Ulmaridae", "Aurelia", "Aurelia aurita", 20),
    ("Cnidaria", "Anthozoa", "Actiniaria", "Actiniidae", "Actinia", "Actinia equina", 12),
    ("Annelida", "Polychaeta", "Capitellida", "Arenicolidae", "Arenicola", "Arenicola marina", 17),
    ("Annelida", "Polychaeta", "Phyllodocida", "Nereididae", "Hediste", "Hediste diversicolor", 11),
    ("Echinodermata", "Asteroidea", "Forcipulatida", "Asteriidae", "Asterias", "Asterias rubens", 17),
    ("Bacillariophyta", "Coscinodiscophyceae", "Thalassiosirales", "Skeletonemataceae", "Skeletonema", "Skeletonema costatum", 15),
    ("Bacillariophyta", "Coscinodiscophyceae", "Thalassiosirales", "Thalassiosiraceae", "Thalassiosira", "Thalassiosira pseudonana", 11),
    ("Rhodophyta", "Florideophyceae", "Gigartinales", "Gigartinaceae", "Chondrus", "Chondrus crispus", 15),
    ("Rhodophyta", "Florideophyceae", "Palmariales", "Palmariaceae", "Palmaria", "Palmaria palmata", 10),
]

# Novel OTUs: the sample sequence is a diverged copy of this *relative*, which is the
# only thing present in the reference DB.  (relative lineage, divergence, reads)
NOVEL = [
    (("Echinodermata", "Ophiuroidea", "Amphilepidida", "Ophiotrichidae", "Ophiothrix", "Ophiothrix fragilis"), 0.27, 9),
    (("Porifera", "Demospongiae", "Suberitida", "Halichondriidae", "Halichondria", "Halichondria panicea"), 0.30, 2),
    (("Chlorophyta", "Ulvophyceae", "Ulvales", "Ulvaceae", "Ulva", "Ulva lactuca"), 0.26, 1),
]

# Reference taxa that are NOT in the sample (realistic database padding).
EXTRA = [
    ("Chordata", "Actinopterygii", "Gadiformes", "Gadidae", "Gadus", "Gadus morhua"),
    ("Chordata", "Actinopterygii", "Scombriformes", "Scombridae", "Scomber", "Scomber scombrus"),
    ("Chordata", "Ascidiacea", "Phlebobranchia", "Cionidae", "Ciona", "Ciona intestinalis"),
    ("Mollusca", "Bivalvia", "Pectinida", "Pectinidae", "Pecten", "Pecten maximus"),
    ("Mollusca", "Gastropoda", "Littorinimorpha", "Littorinidae", "Littorina", "Littorina littorea"),
    ("Arthropoda", "Copepoda", "Calanoida", "Calanidae", "Calanus", "Calanus finmarchicus"),
    ("Arthropoda", "Malacostraca", "Decapoda", "Cancridae", "Cancer", "Cancer pagurus"),
    ("Cnidaria", "Hydrozoa", "Leptothecata", "Obeliidae", "Obelia", "Obelia geniculata"),
    ("Echinodermata", "Echinoidea", "Camarodonta", "Parechinidae", "Paracentrotus", "Paracentrotus lividus"),
    ("Bacillariophyta", "Mediophyceae", "Chaetocerotales", "Chaetocerotaceae", "Chaetoceros", "Chaetoceros socialis"),
    ("Ochrophyta", "Phaeophyceae", "Fucales", "Fucaceae", "Fucus", "Fucus vesiculosus"),
    ("Annelida", "Polychaeta", "Sabellida", "Sabellidae", "Sabella", "Sabella pavonina"),
    ("Chordata", "Mammalia", "Artiodactyla", "Delphinidae", "Tursiops", "Tursiops truncatus"),
    ("Chordata", "Actinopterygii", "Moroniformes", "Moronidae", "Dicentrarchus", "Dicentrarchus labrax"),
    ("Mollusca", "Cephalopoda", "Sepiida", "Sepiidae", "Sepia", "Sepia officinalis"),
    ("Arthropoda", "Malacostraca", "Decapoda", "Penaeidae", "Penaeus", "Penaeus monodon"),
    ("Cnidaria", "Anthozoa", "Scleractinia", "Acroporidae", "Acropora", "Acropora millepora"),
    ("Porifera", "Demospongiae", "Haplosclerida", "Chalinidae", "Haliclona", "Haliclona oculata"),
    ("Streptophyta", "Magnoliopsida", "Alismatales", "Zosteraceae", "Zostera", "Zostera marina"),
    ("Chlorophyta", "Ulvophyceae", "Bryopsidales", "Caulerpaceae", "Caulerpa", "Caulerpa taxifolia"),
    ("Bacteroidota", "Flavobacteriia", "Flavobacteriales", "Flavobacteriaceae", "Polaribacter", "Polaribacter sp."),
    ("Echinodermata", "Holothuroidea", "Holothuriida", "Holothuriidae", "Holothuria", "Holothuria tubulosa"),
]

READ_ERROR = 0.02  # per-base substitution rate of simulated reads
BASES = np.array(list("ACGT"))


def _random_seq(rng, n):
    gc = rng.uniform(0.42, 0.58)
    p = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(rng.choice(BASES, size=n, p=p))


def _mutate(rng, seq, rate):
    arr = np.array(list(seq))
    hit = rng.random(len(arr)) < rate
    idx = np.searchsorted(BASES, arr[hit])
    arr[hit] = BASES[(idx + rng.integers(1, 4, hit.sum())) % 4]
    return "".join(arr)


def _wrap(seq, width=80):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def build(seed: int = 7):
    rng = np.random.default_rng(seed)

    # --- reference DB
    refs, ref_seq = [], {}
    all_taxa = [t[:6] for t in KNOWN] + [n[0] for n in NOVEL] + EXTRA
    for lin in all_taxa:
        ref_seq[lin[5]] = _random_seq(rng, int(rng.integers(235, 266)))
        refs.append(lin)

    ref_lines = []
    for i, lin in enumerate(refs, 1):
        lineage = ";".join(x.replace(" ", "_") for x in lin)
        ref_lines.append(f">REF{i:03d} lineage={lineage}\n{_wrap(ref_seq[lin[5]])}")

    # --- sample OTUs (true sequences)
    otus = []  # (sequence, n_reads)
    for *lin, n in KNOWN:
        otus.append((_mutate(rng, ref_seq[lin[5]], rng.uniform(0.0, 0.012)), n))
    for lin, div, n in NOVEL:
        otus.append((_mutate(rng, ref_seq[lin[5]], div), n))

    # --- reads
    records = []
    for seq, n in otus:
        w = rng.uniform(0.0, 1.5, len(SITES))
        w[0] += 1.0                       # Reef_East is the most diverse site
        w /= w.sum()
        for _ in range(n):
            site = SITES[int(rng.choice(len(SITES), p=w))]
            day = START + timedelta(days=int(rng.integers(0, DAYS)))
            records.append((_mutate(rng, seq, READ_ERROR), site, day))

    n_good = len(records)
    # --- junk reads that should fail QC (to total 750 reads)
    n_junk = 750 - n_good
    kinds = (["short"] * 252 + ["n"] * 120 + ["lowc"] * 60 + ["chim"] * 20)[:n_junk]
    for kind in kinds:
        site = SITES[int(rng.integers(0, len(SITES)))]
        day = START + timedelta(days=int(rng.integers(0, DAYS)))
        if kind == "short":
            s = _random_seq(rng, int(rng.integers(30, 96)))
        elif kind == "n":
            s = list(_random_seq(rng, 220))
            for p in rng.choice(220, int(220 * rng.uniform(0.08, 0.2)), replace=False):
                s[p] = "N"
            s = "".join(s)
        elif kind == "chim":      # PCR chimera: left half of one taxon + right half of another
            a, b = rng.choice(len(KNOWN), 2, replace=False)
            while KNOWN[a][4] == KNOWN[b][4]:
                b = int(rng.integers(0, len(KNOWN)))
            s = _mutate(rng, otus[a][0][:125] + otus[b][0][125:], READ_ERROR)
        else:
            unit = ["AC", "GT", "A", "TG", "CA"][int(rng.integers(0, 5))]
            s = _mutate(rng, (unit * 200)[:200], 0.01)
        records.append((s, site, day))

    order = rng.permutation(len(records))
    read_lines = []
    for n, i in enumerate(order, 1):
        s, site, day = records[i]
        read_lines.append(f">read_{n:04d} site={site} date={day.isoformat()}\n{_wrap(s)}")
    return "\n".join(ref_lines) + "\n", "\n".join(read_lines) + "\n"


def write(seed: int = 7) -> None:
    """Write the bundled demo files (fixed seed => reproducible)."""
    DATA_DIR.mkdir(exist_ok=True)
    ref, reads = build(seed)
    (DATA_DIR / "reference_db.fasta").write_text(ref)
    (DATA_DIR / "demo_reads.fasta").write_text(reads)


if __name__ == "__main__":
    write()
    print("Wrote", DATA_DIR / "reference_db.fasta", "and", DATA_DIR / "demo_reads.fasta")
