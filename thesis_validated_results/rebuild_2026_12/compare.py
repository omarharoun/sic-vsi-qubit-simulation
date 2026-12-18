"""Side-by-side comparison of the December 2026 rebuild with the saved results.

DECEMBER 2026 REBUILD, NOT THE ORIGINAL CODE. Reads results/counts.json,
results/structure.json and results/joint_timing.json, recomputes the saved
analysis (Bonferroni Clopper-Pearson family, conservative difference and
coded-minus-bare bounds) for the rebuilt counts, and tests every rebuilt count
against the saved one with a two-sided Fisher exact test, Bonferroni-corrected
across the cases of each study. Writes results/comparison.json and
results/comparison.md.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "reproducibility"))
from bare import bare_circuit, exact_output_error  # noqa: E402
from stats import (bonferroni_family, difference_bounds, fisher_exact_two_sided,  # noqa: E402
                   paired_sign_test_two_sided)

DATA = os.path.join(HERE, "..", "data")
RES = os.path.join(HERE, "results")
STUDIES = {"timed_scaling500": (11, "fixed rounds"), "drounds500": (20, "d rounds, legacy order"),
           "reordered500": (21, "d rounds, revised order")}


def load(name):
    return json.load(open(os.path.join(DATA, name)))


def pct(x):
    return f"{100 * x:.1f}%"


def iv(b):
    return f"[{100 * b[0]:.1f}, {100 * b[1]:.1f}]%"


def study_block(study, variant, counts):
    saved = load(f"{study}_audited_results.json")
    srows = {(r["distance"], r["basis"]): r for r in saved["rows"]}
    keys = [k for k in counts if k.startswith(f"{study}_{variant}_")]
    rows = []
    for k in keys:
        c = counts[k]
        d, b = c["case"]["d"], c["case"]["basis"]
        rows.append(dict(distance=d, basis=b, shots=c["shots_done"], known_failures=c["known_failures"],
                         unknown=c["unknown"], duration_s=c["stats"]["dephasing_duration_s"],
                         schedule_duration_s=c["stats"]["duration_s"]))
    rows.sort(key=lambda r: (r["basis"] != "Z", r["distance"]))
    fam = bonferroni_family(rows)
    alpha_cases = 0.05 / len(rows)
    for r, f in zip(rows, fam):
        r.update(f)
        s = srows[(r["distance"], r["basis"])]
        r["saved_known_failures"] = s["known_failures"]
        r["saved_bounds"] = s["failure_probability_bounds"]
        r["fisher_p_vs_saved"] = fisher_exact_two_sided(r["known_failures"], r["shots"], s["known_failures"], s["shots"])
        r["differs_from_saved"] = r["fisher_p_vs_saved"] < alpha_cases
        if study != "timed_scaling500":
            bare = exact_output_error(bare_circuit(r["basis"], r["duration_s"])[0])[0]
            r["bare_error"] = bare
            r["coded_minus_bare_bounds"] = (r["failure_probability_bounds"][0] - bare,
                                            r["failure_probability_bounds"][1] - bare)
            su = {(u["distance"], u["basis"]): u for u in saved["unencoded_comparisons"]}[(r["distance"], r["basis"])]
            r["saved_bare_error"] = su["bare_error"]
            r["saved_coded_minus_bare_bounds"] = su["coded_minus_bare_bounds"]
    comps = []
    for sc in saved["comparisons"]:
        f = next(r for r in rows if r["distance"] == sc["from_distance"] and r["basis"] == sc["basis"])
        t = next(r for r in rows if r["distance"] == sc["to_distance"] and r["basis"] == sc["basis"])
        comps.append(dict(basis=sc["basis"], from_distance=sc["from_distance"], to_distance=sc["to_distance"],
                          difference_bounds=difference_bounds(f["failure_probability_bounds"], t["failure_probability_bounds"]),
                          saved_difference_bounds=sc["difference_bounds"]))
    return dict(study=study, notebook=STUDIES[study][0], variant=variant, rows=rows, comparisons=comps,
                case_alpha=alpha_cases)


def verdict(b):
    if b[1] < 0:
        return "lower (interval below 0)"
    if b[0] > 0:
        return "higher (interval above 0)"
    return "inconclusive (includes 0)"


def main():
    counts = json.load(open(os.path.join(RES, "counts.json")))
    blocks = [study_block(s, v, counts) for s in STUDIES for v in ("native", "matched")]
    out = dict(blocks=blocks)
    md = []
    for B in blocks:
        md.append(f"#### Notebook {B['notebook']}: {B['study']} ({STUDIES[B['study']][1]}), rebuild {B['variant']} timing\n")
        md.append(f"Cases differ from the saved count when the two-sided Fisher exact p is below {B['case_alpha']:.4f} (0.05 split over {len(B['rows'])} cases).\n")
        md.append("| d | basis | dephasing time | saved failures | rebuild failures | rebuild risk bound | Fisher p | differs? |")
        md.append("|---|---|---|---|---|---|---|---|")
        for r in B["rows"]:
            md.append(f"| {r['distance']} | {r['basis']} | {r['duration_s']:.3f} s | {r['saved_known_failures']}/500 | "
                      f"{r['known_failures']}/{r['shots']} ({r['unknown']} unknown) | {iv(r['failure_probability_bounds'])} | "
                      f"{r['fisher_p_vs_saved']:.2g} | {'yes' if r['differs_from_saved'] else 'no'} |")
        md.append("")
        md.append("| basis | distances | saved difference bounds | rebuild difference bounds | rebuild verdict |")
        md.append("|---|---|---|---|---|")
        for c in B["comparisons"]:
            md.append(f"| {c['basis']} | {c['from_distance']} to {c['to_distance']} | {iv(c['saved_difference_bounds'])} | "
                      f"{iv(c['difference_bounds'])} | {verdict(c['difference_bounds'])} |")
        if "bare_error" in B["rows"][0]:
            md.append("")
            md.append("| d | basis | saved bare | rebuild bare | saved coded minus bare | rebuild coded minus bare | rebuild verdict |")
            md.append("|---|---|---|---|---|---|---|")
            for r in B["rows"]:
                md.append(f"| {r['distance']} | {r['basis']} | {pct(r['saved_bare_error'])} | {pct(r['bare_error'])} | "
                          f"{iv(r['saved_coded_minus_bare_bounds'])} | {iv(r['coded_minus_bare_bounds'])} | "
                          f"coded {verdict(r['coded_minus_bare_bounds']).replace('lower', 'better').replace('higher', 'worse')} |")
        md.append("")
    # notebook 19 and 21 structure
    sp = os.path.join(RES, "structure.json")
    if os.path.exists(sp):
        st = json.load(open(sp))["rows"]
        sched = {(r["distance"], r["basis"]): r for r in load("scalable_distance_schedule.json")["rows"]}
        reord = {(r["distance"], r["basis"]): r for r in load("scalable_drounds_reordered_timed.json")["rows"]}
        md.append("#### Notebook 19 and 21: d-round schedule structure\n")
        md.append("| d | basis | remote CX saved / rebuild | detectors saved / rebuild | signature groups saved / rebuild | ambiguous saved / rebuild | legacy duration saved / rebuild | revised duration saved / rebuild |")
        md.append("|---|---|---|---|---|---|---|---|")
        for r in st:
            s = sched[(r["distance"], r["basis"])]
            ro = reord.get((r["distance"], r["basis"]))
            ro_dur = f"{ro['duration_s']:.3f}" if ro else "not saved"
            md.append(f"| {r['distance']} | {r['basis']} | {s['remote_CX']} / {r['remote_CX']} | {s['detectors']} / {r['detectors']} | "
                      f"{s['single_event_groups']} / {r['signature_groups']} | {s['ambiguous_groups']} / {r['ambiguous_groups']} | "
                      f"{s['assigned_duration_16links_s']:.3f} / {r['duration_legacy_s']:.3f} s | "
                      f"{ro_dur} / {r['duration_revised_s']:.3f} s |")
        out["structure"] = st
        md.append("")
        md.append("The saved signature-group counts include the empty signature, so they are one more than the rebuild's count of non-empty groups; the rebuilt detector error models have exactly the saved number of mechanisms.")
        md.append("")
    jp = os.path.join(RES, "joint_timing.json")
    if os.path.exists(jp):
        J = json.load(open(jp))
        rows = J["rows"]
        n = len(rows)
        m = sum(r["mean"] == "fail" for r in rows); c = sum(r["conditioned"] == "fail" for r in rows)
        um = sum(r["mean"] == "unknown" for r in rows); uc = sum(r["conditioned"] == "unknown" for r in rows)
        imp = sum(r["mean"] == "fail" and r["conditioned"] == "ok" for r in rows)
        wor = sum(r["mean"] == "ok" and r["conditioned"] == "fail" for r in rows)
        fam = bonferroni_family([dict(known_failures=c, unknown=uc, shots=n), dict(known_failures=m, unknown=um, shots=n)])
        p = paired_sign_test_two_sided(imp, wor) if (um + uc) == 0 else None
        saved = load("joint2000_evaluation.json")
        out["joint_timing"] = dict(shots=n, conditioned_failures=c, mean_failures=m, unknown=um + uc, improved=imp,
                                   worsened=wor, paired_p=p, intervals=fam)
        md.append("#### Notebook 18: mean-timing versus timing-conditioned decoder (simplified rebuild, not like for like)\n")
        md.append("| quantity | saved (40-cell adaptive instrument) | rebuild (d=3 X, fixed rounds, no follow-up) |")
        md.append("|---|---|---|")
        md.append(f"| conditioned decoder failures | {saved['summary']['conditioned']['known_failures']}/2000 | {c}/{n} {iv(fam[0]['failure_probability_bounds'])} |")
        md.append(f"| mean-model decoder failures | {saved['summary']['mean_model']['known_failures']}/2000 | {m}/{n} {iv(fam[1]['failure_probability_bounds'])} |")
        md.append(f"| improved / worsened by conditioning | {saved['improved']} / {saved['worsened']} | {imp} / {wor} |")
        md.append(f"| paired exact p | {saved['paired_two_sided_exact_p']} | {p if p is None else round(p, 3)} |")
        md.append("")
    json.dump(out, open(os.path.join(RES, "comparison.json"), "w"), indent=1)
    open(os.path.join(RES, "comparison.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
