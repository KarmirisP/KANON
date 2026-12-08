#!/usr/bin/env python3
"""
KANON Paper II (Rev. 3) — Gate P6/P7 Programmatic Verification,
Scientific-Content Immutability Comparator & Administrative Change Ledger
"""
from __future__ import annotations

import difflib
import hashlib
import json
import re
import time
from pathlib import Path

P2_REV3 = Path(__file__).resolve().parent
P2_REV2 = P2_REV3.parent / "KANON_PAPER2_REV2"
P1_REV1 = P2_REV3.parent / "KANON_PAPER1_REV1"
STAGE_A = P2_REV3.parent.parent / "research/KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE/archives/KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE_MASTER_BUNDLE.tar.gz"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def extract_display_equations(tex: str) -> list[str]:
    pat = re.compile(r"\\begin\{(equation\*?|align\*?|gather\*?|multline\*?)\}(.*?)\\end\{\1\}", re.S)
    return [re.sub(r"\s+", " ", m.group(0).strip()) for m in pat.finditer(tex)]


def main() -> None:
    t0 = time.time()
    print("=" * 78)
    print("VERIFY KANON PAPER II (REV. 3) — GATES P6 & P7")
    print("=" * 78)

    t2 = (P2_REV2 / "KANON_PAPER2_REV2.tex").read_text()
    t3 = (P2_REV3 / "KANON_PAPER2_REV3.tex").read_text()
    log = (P2_REV3 / "KANON_PAPER2_REV3.log").read_text(errors="ignore")
    blg = (P2_REV3 / "KANON_PAPER2_REV3.blg").read_text(errors="ignore")
    bib = (P2_REV3 / "references.bib").read_text()

    # 1. Exact display-equation immutability
    eq2 = extract_display_equations(t2)
    eq3 = extract_display_equations(t3)
    eq_identical = (eq2 == eq3 and len(eq2) > 0)

    # 2. Line-by-line diff classification
    lines2 = t2.splitlines()
    lines3 = t3.splitlines()
    sm = difflib.SequenceMatcher(None, lines2, lines3)
    hunks = []
    disallowed = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            continue
        old_blk = "\n".join(lines2[i1:i2])
        new_blk = "\n".join(lines3[j1:j2])
        if i1 < 75 and ("Revision 2" in old_blk or "Rev.~1" in old_blk or "AI-Assisted Methodology" in new_blk):
            cat = "administrative_header_paper1_ref_and_ai_methodology"
        elif i1 >= 348 and ("verify\\_paper2\\_rev" in new_blk or "Data and Code Availability" in new_blk or "Declaration of Generative Artificial Intelligence Use" in new_blk or "Rev.~2/3" in new_blk):
            cat = "availability_acknowledgements_ai_disclosure_and_rev_label"
        else:
            cat = "UNCLASSIFIED_DISALLOWED"
            disallowed.append({"old_lines": [i1 + 1, i2], "new_lines": [j1 + 1, j2], "old": old_blk[:200], "new": new_blk[:200]})
        hunks.append({"tag": tag, "old_lines": [i1 + 1, i2], "new_lines": [j1 + 1, j2], "category": cat})

    # 3. Compilation & reference checks
    has_latex_err = bool(re.search(r"^!\s", log, re.M))
    undef_ref = bool(re.search(r"Reference `.*' on page .* undefined|There were undefined references", log))
    undef_cit = bool(re.search(r"Citation `.*' on page .* undefined|There were undefined citations", log))
    bib_err = bool(re.search(r"error message", blg, re.I))
    pdf_ok = (P2_REV3 / "KANON_PAPER2_REV3.pdf").is_file() and (P2_REV3 / "KANON_PAPER2_REV3.pdf").stat().st_size > 500_000

    # 4. Limitations L1-L8 & all 17 Stage A / cosmology numerical anchors verbatim preserved
    lims_ok = all(f"\\texttt{{L{i}}}" in t3 for i in range(1, 9))
    anchors = [
        "17377547/200", "-29883/40", "43/120", "0.50056489", "0.00250955", "0.00104582",
        "0.337245", "2.893", "1.6492", "1.3466", "2.3964", "1477", "0.1956",
        "1.745", "2.224", "16.58884", "0.118985", "2973.5906", "2.4623",
    ]
    anchors_ok = all(a in t3 for a in anchors)

    links_ok = (
        "https://github.com/KarmirisP/KANON" in t3
        and "https://doi.org/10.5281/zenodo.24968103" in t3
        and "Karmiris2026_KANON_v1" in t3
        and "Karmiris2026_KANON_v1" in bib
        and "10.5281/zenodo.24968103" in bib
        and "1404.1003" in bib
        and "1404.1009" not in bib
        and "10.1103/tr6y-kpc6" in bib
    )
    no_gdrive = ("gdrive_user" not in t3 and "Google Drive" not in t3)
    ai_decl_ok = (
        "Declaration of Generative Artificial Intelligence Use" in t3
        and "OpenAI (ChatGPT and associated reasoning and coding models) and Google (Gemini and associated reasoning and coding models)" in t3
        and "Artificial intelligence systems are not listed as authors." in t3
    )
    no_p3 = not any(w in t3 for w in ["KANON-CB80", "SIDM30-G", "DDO154", "NGC2841", "CB6A"])

    # 5. Historical archives immutable
    h_p1 = sha256_file(P1_REV1 / "KANON_PAPER1_REV1_MASTER_BUNDLE.tar.gz")
    h_p2 = sha256_file(P2_REV2 / "KANON_PAPER2_REV2_MASTER_BUNDLE.tar.gz")
    h_sa = sha256_file(STAGE_A)
    hist_ok = (
        h_p1 == "bd368d61aaf2a80a4ee863868444993013fb364f85ad0584ea906ae007b28fef"
        and h_p2 == "351d86baa28824ae25598ea0c353a829d982ddede0d42fbc4e76f11943736f27"
        and h_sa == "3f0515663f10efba88efbb4c6bf86f283b8914ec16177a28bed69883985bf892"
    )

    checks = {
        "C1_zero_latex_errors_and_pdf_compiled": (not has_latex_err and pdf_ok),
        "C2_zero_undefined_refs_citations_bibtex_errors": (not undef_ref and not undef_cit and not bib_err),
        "C3_display_equations_100pct_identical_to_Rev2": eq_identical,
        "C4_all_tex_diff_hunks_strictly_administrative": (len(disallowed) == 0 and len(hunks) > 0),
        "C5_limitations_L1_L8_and_all_19_StageA_anchors_preserved": (lims_ok and anchors_ok),
        "C6_public_GitHub_Zenodo_DOI_links_bib_repairs_and_zero_gdrive": (links_ok and no_gdrive),
        "C7_IOP_AI_disclosure_present_and_zero_Paper3_content": (ai_decl_ok and no_p3),
        "C8_all_historical_master_archives_untouched": hist_ok,
    }
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")

    report = {
        "manuscript": "KANON_PAPER2_REV3",
        "predecessor": "KANON_PAPER2_REV2",
        "pdf_size_bytes": (P2_REV3 / "KANON_PAPER2_REV3.pdf").stat().st_size,
        "display_equations_count_rev2": len(eq2),
        "display_equations_count_rev3": len(eq3),
        "display_equations_identical": eq_identical,
        "total_diff_hunks": len(hunks),
        "disallowed_diff_hunks": disallowed,
        "classified_diff_hunks": hunks,
        "bibliography_repairs": [
            "Fixed Dev2014_DMPT arXiv eprint typo 1404.1009 -> verified 1404.1003 and added DOI 10.1016/j.nuclphysb.2014.06.020.",
            "Updated DESI2025_DR2 to published Phys. Rev. D 112, 083515 (2025), DOI 10.1103/tr6y-kpc6.",
            "Added verified DOIs for Starobinsky1980, Weinberg1980_Thresholds, Hall1981_Thresholds, Bertolini2009_SO10 and verified proceedings details for DimopoulosWilczek1981.",
            "Updated Karmiris2026_Paper1 title and linked to Zenodo v1.0.0; added formal Zenodo software citation Karmiris2026_KANON_v1 (version DOI 10.5281/zenodo.24968103)."
        ],
        "historical_archive_hashes": {"Paper1_Rev1": h_p1, "Paper2_Rev2": h_p2, "StageA": h_sa},
        "checks": checks,
        "elapsed_s": round(time.time() - t0, 3),
    }
    out = P2_REV3 / "ADMIN_CHANGE_LEDGER_AND_IMMUTABILITY_REPORT.json"
    out.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\n  [SUMMARY] {sum(checks.values())}/{len(checks)} PASS | equations={len(eq3)}/{len(eq2)} identical | admin hunks={len(hunks)}, disallowed={len(disallowed)}")
    assert all(checks.values()), f"Paper II Rev3 verification failed: {checks}"
    print(f"[SAVED] {out}")


if __name__ == "__main__":
    main()
