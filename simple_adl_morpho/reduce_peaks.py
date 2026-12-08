"""Filter the candidate CSV by SIG and MODULUS, then remove duplicate stars.

Steps, in this order:
    1. Keep rows with SIG > sig_min                 (if --sig-min is given)
    2. Keep rows with mod_min < MODULUS < mod_max   (if --mod-min/--mod-max are given)
    3. Remove duplicates: rows with the same RA and Dec are duplicates; the
       first remaining row for each coordinate is kept.

Filtering first means a star is kept if any of its rows passes the conditions.

Examples:
    python reduce_peaks.py candidate_list.csv out.csv  #just removing duplicates
    python reduce_peaks.py candidate_list.csv out.csv --sig-min 5 --mod-min 17.5 --mod-max 20.5
"""
import argparse

DEFAULT_IN = "candidate_mopho_sigma5.csv"
DEFAULT_OUT = "candidate_mopho_sigma5_unique.csv"


def main(in_path=DEFAULT_IN, out_path=DEFAULT_OUT, sig_min=None, mod_min=None, mod_max=None):
    with open(in_path, newline="") as f:
        lines = f.readlines()

    header = lines[0].rstrip("\n")          # e.g. "# SIG\tra\tdec\t..." or "# SIG,ra,dec,..."
    delim = "," if "," in header else "\t"
    cols = header.lstrip("# ").split(delim)
    sig_i = cols.index("SIG")
    ra_i, dec_i = cols.index("ra"), cols.index("dec")
    mod_i = cols.index("MODULUS")

    seen = set()
    kept = []
    n_total = 0
    n_sig_removed = 0
    n_mod_removed = 0
    n_dup_removed = 0
    for line in lines[1:]:
        if not line.strip():
            continue
        n_total += 1
        fields = line.rstrip("\n").split(delim)

        # Step 1 and 2: filters first
        if sig_min is not None and not float(fields[sig_i]) > sig_min:
            n_sig_removed += 1
            continue
        modulus = float(fields[mod_i])
        if mod_min is not None and mod_max is not None and not (mod_min < modulus < mod_max):
            n_mod_removed += 1
            continue

        # Step 3: remove duplicates (compare as numbers so 3.49e+02 and 349.1 style differences don't hide duplicates)
        key = (float(fields[ra_i]), float(fields[dec_i]))
        if key in seen:
            n_dup_removed += 1
            continue
        seen.add(key)
        kept.append(line.rstrip("\n"))

    with open(out_path, "w", newline="") as f:
        f.write(header + "\n")
        f.write("\n".join(kept) + "\n")

    print(f"input rows:   {n_total}")
    if sig_min is not None:
        print(f"removed by SIG filter (SIG > {sig_min}): {n_sig_removed}")
    if mod_min is not None and mod_max is not None:
        print(f"removed by MODULUS filter ({mod_min} < MODULUS < {mod_max}): {n_mod_removed}")
    print(f"duplicates removed: {n_dup_removed}")
    print(f"unique rows written: {len(kept)} -> {out_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Apply optional SIG and MODULUS filters, then deduplicate by RA/Dec.")
    parser.add_argument("input", nargs="?", default=DEFAULT_IN)
    parser.add_argument("output", nargs="?", default=DEFAULT_OUT)
    parser.add_argument("--sig-min", type=float, default=None, help="keep rows with SIG > this value")
    parser.add_argument("--mod-min", type=float, default=None, help="keep rows with MODULUS > this value")
    parser.add_argument("--mod-max", type=float, default=None, help="keep rows with MODULUS < this value")
    a = parser.parse_args()
    main(a.input, a.output, a.sig_min, a.mod_min, a.mod_max)
