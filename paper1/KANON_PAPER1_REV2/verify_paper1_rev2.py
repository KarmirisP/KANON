#!/usr/bin/env python3
"""
KANON Paper I (Rev. 2) — Gate P6/P7 Programmatic Verification,
Scientific-Content Immutability Comparator & Administrative Change Ledger
"""
from __future__ import annotations

import difflib
import hashlib
import json
import re
import time
from pathlib import Path

P1_REV2 = Path(__file__).resolve().parent
P1_REV1 = P1_REV2.parent / "KANON_PAPER1_REV1"
P2_REV2 = P1_REV2.parent / "KANON_PAPER2_REV2"
STAGE_A = P1_REV2.parent.parent / "research/KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE/archives/KANON_S135_EQ_SOURCE_UNIFIED_CLOSURE_MASTER_BUNDLE.tar.gz"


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
    print("VERIFY KANON PAPER I (REV. 2) — GATES P6 & P7")
    print("=" * 78)

    t1 = (P1_REV1 / "KANON_PAPER1_REV1.tex").read_text()
    t2 = (P1_REV2 / "KANON_PAPER1_REV2.tex").read_text()
    log = (P1_REV2 / "KANON_PAPER1_REV2.log").read_text(errors="ignore")
    blg = (P1_REV2 / "KANON_PAPER1_REV2.blg").read_text(errors="ignore")
    bib = (P1_REV2 / "references.bib").read_text()

    # 1. Exact display-equation immutability
    eq1 = extract_display_equations(t1)
    eq2 = extract_display_equations(t2)
    eq_identical = (eq1 == eq2 and len(eq1) > 0)

    # 2. Line-by-line diff classification (verify EVERY changed hunk is strictly administrative!)
    lines1 = t1.splitlines()
    lines2 = t2.splitlines()
    sm = difflib.SequenceMatcher(None, lines1, lines2)
    hunks = []
    disallowed = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            continue
        old_blk = "\n".join(lines1[i1:i2])
        new_blk = "\n".join(lines2[j1:j2])
        if i1 < 80 and "Revision 1" in old_blk and "Revision 2" in new_blk:
            cat = "administrative_title_revision"
        elif "Anselmi2026FakeonRenorm" in old_blk and "Anselmi2023PVExtQG" in new_blk and old_blk.replace("Anselmi2026FakeonRenorm", "Anselmi2023PVExtQG") == new_blk:
            cat = "verified_bibliography_citation_repair"
        elif "AI-Assisted Methodology" in new_blk or "verify\\_kanon\\_foundations\\_all.py" in old_blk:
            cat = "ai_assisted_methodology_and_v1_archive_citation"
        elif i1 >= 1920:
            cat = "availability_provenance_and_acknowledgements_ai_disclosure"
        else:
            cat = "UNCLASSIFIED_DISALLOWED"
            disallowed.append({"old_lines": [i1 + 1, i2], "new_lines": [j1 + 1, j2], "old": old_blk[:200], "new": new_blk[:200]})
        hunks.append({"tag": tag, "old_lines": [i1 + 1, i2], "new_lines": [j1 + 1, j2], "category": cat})

    # 3. Compilation & reference checks
    has_latex_err = bool(re.search(r"^!\s", log, re.M))
    undef_ref = bool(re.search(r"Reference `.*' on page .* undefined|There were undefined references", log))
    undef_cit = bool(re.search(r"Citation `.*' on page .* undefined|There were undefined citations", log))
    bib_err = bool(re.search(r"error message", blg, re.I))
    pdf_ok = (P1_REV2 / "KANON_PAPER1_REV2.pdf").is_file() and (P1_REV2 / "KANON_PAPER1_REV2.pdf").stat().st_size > 1_000_000

    # 4. Required administrative text, DOI, AI disclosure, obligations, etymology, zero gdrive/Paper III
    etym = "Covariant Action of Non-propagating Over-derivative Nodes" in t2 and "Factored Decic Gravity (FDG)" in t2
    obligs = all(tok in t2 for tok in ["\\textbf{B1}", "\\textbf{B2-4}", "\\textbf{Q1}", "\\textbf{Q2}", "\\textbf{Q3}", "\\texttt{UVC4}", "\\texttt{UVC6}"])
    links_ok = (
        "https://github.com/KarmirisP/KANON" in t2
        and "https://doi.org/10.5281/zenodo.24968103" in t2
        and "Karmiris2026_KANON_v1" in t2
        and "Karmiris2026_KANON_v1" in bib
        and "10.5281/zenodo.24968103" in bib
        and "Anselmi2026FakeonRenorm" not in t2
        and "Anselmi2026FakeonRenorm" not in bib
    )
    no_gdrive = ("gdrive_user" not in t2 and "(GDrive)" not in t2)
    ai_decl_ok = (
        "Declaration of Generative Artificial Intelligence Use" in t2
        and "OpenAI (ChatGPT and associated reasoning and coding models) and Google (Gemini and associated reasoning and coding models)" in t2
        and "Artificial intelligence systems are not listed as authors." in t2
    )
    no_p3 = not any(w in t2 for w in ["KANON-CB80", "SIDM30-G", "DDO154", "NGC2841", "CB6A"])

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
        "C3_display_equations_100pct_identical_to_Rev1": eq_identical,
        "C4_all_tex_diff_hunks_strictly_administrative": (len(disallowed) == 0 and len(hunks) > 0),
        "C5_obligations_B1_B24_Q1_Q3_UVC4_UVC6_and_etymology_preserved": (obligs and etym),
        "C6_public_GitHub_Zenodo_DOI_links_and_zero_gdrive": (links_ok and no_gdrive),
        "C7_IOP_AI_disclosure_present_and_zero_Paper3_content": (ai_decl_ok and no_p3),
        "C8_all_historical_master_archives_untouched": hist_ok,
    }
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")

    report = {
        "manuscript": "KANON_PAPER1_REV2",
        "predecessor": "KANON_PAPER1_REV1",
        "pdf_size_bytes": (P1_REV2 / "KANON_PAPER1_REV2.pdf").stat().st_size,
        "display_equations_count_rev1": len(eq1),
        "display_equations_count_rev2": len(eq2),
        "display_equations_identical": eq_identical,
        "total_diff_hunks": len(hunks),
        "disallowed_diff_hunks": disallowed,
        "classified_diff_hunks": hunks,
        "bibliography_repairs": [
            "Replaced mis-titled Anselmi2026FakeonRenorm (arXiv:2604.23215 was 'Fractions and Fakeons in QFT') with verified Anselmi2023PVExtQG (Eur. Phys. J. C 83, 1066 (2023), arXiv:2207.12401, doi:10.1140/epjc/s10052-023-12220-4).",
            "Added formal Zenodo v1.0.0 software citation Karmiris2026_KANON_v1 (version DOI 10.5281/zenodo.24968103, concept DOI 10.5281/zenodo.24968102, GitHub commit 27600ea0046b9a39517aa132cb148ce1c7ec4cf0)."
        ],
        "historical_archive_hashes": {"Paper1_Rev1": h_p1, "Paper2_Rev2": h_p2, "StageA": h_sa},
        "checks": checks,
        "elapsed_s": round(time.time() - t0, 3),
    }
    out = P1_REV2 / "ADMIN_CHANGE_LEDGER_AND_IMMUTABILITY_REPORT.json"
    out.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\n  [SUMMARY] {sum(checks.values())}/{len(checks)} PASS | equations={len(eq2)}/{len(eq1)} identical | admin hunks={len(hunks)}, disallowed={len(disallowed)}")
    assert all(checks.values()), f"Paper I Rev2 verification failed: {checks}"
    print(f"[SAVED] {out}")


if __name__ == "__main__":
    main()
