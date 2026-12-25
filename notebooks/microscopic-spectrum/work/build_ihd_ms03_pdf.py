from __future__ import annotations

import html
import json
import textwrap
from collections import Counter
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import (
    Image,
    KeepTogether,
    ListFlowable,
    ListItem,
    PageBreak,
    Paragraph,
    Preformatted,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "ihd_microscopic_spectrum"
FIG = OUT / "figures"
PDF = OUT / "IHD_MS03_Latest_Derivations_Report.pdf"


def load_json(name: str):
    return json.loads((OUT / name).read_text())


def status_counts(rows: list[dict]) -> Counter:
    return Counter(row["status"] for row in rows)


def para(text: str, style: ParagraphStyle) -> Paragraph:
    return Paragraph(html.escape(text), style)


def code(text: str, width: int = 90) -> Preformatted:
    wrapped: list[str] = []
    for line in str(text).splitlines() or [""]:
        if len(line) <= width:
            wrapped.append(line)
        else:
            wrapped.extend(textwrap.wrap(line, width=width, subsequent_indent="  "))
    return Preformatted("\n".join(wrapped), STYLES["CodeBlock"])


def figure(path: Path, caption: str, width: float = 6.35 * inch) -> KeepTogether:
    image = Image(str(path))
    image._restrictSize(width, 4.55 * inch)
    return KeepTogether(
        [
            image,
            Spacer(1, 0.06 * inch),
            Paragraph(html.escape(caption), STYLES["Caption"]),
        ]
    )


def validation_table(title: str, rows: list[dict]) -> list:
    counts = status_counts(rows)
    data = [
        ["Layer", "PASS", "FAIL", "OPEN"],
        [title, str(counts.get("PASS", 0)), str(counts.get("FAIL", 0)), str(counts.get("OPEN", 0))],
    ]
    table = Table(data, hAlign="LEFT", colWidths=[2.65 * inch, 0.8 * inch, 0.8 * inch, 0.8 * inch])
    table.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#243447")),
                ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
                ("GRID", (0, 0), (-1, -1), 0.25, colors.HexColor("#9aa4ad")),
                ("BACKGROUND", (0, 1), (-1, -1), colors.HexColor("#f7f8fa")),
                ("ALIGN", (1, 1), (-1, -1), "CENTER"),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 7),
                ("TOPPADDING", (0, 0), (-1, -1), 7),
            ]
        )
    )
    return [table, Spacer(1, 0.14 * inch)]


def bullet_list(items: list[str]) -> ListFlowable:
    return ListFlowable(
        [ListItem(para(item, STYLES["Body"])) for item in items],
        bulletType="bullet",
        leftIndent=18,
    )


def on_page(canvas, doc) -> None:
    canvas.saveState()
    canvas.setFont("Helvetica", 8)
    canvas.setFillColor(colors.HexColor("#68717a"))
    canvas.drawString(doc.leftMargin, 0.42 * inch, "IHD MS03 latest derivations - exploratory, falsifiable, not canonical promotion")
    canvas.drawRightString(letter[0] - doc.rightMargin, 0.42 * inch, f"Page {doc.page}")
    canvas.restoreState()


STYLES = getSampleStyleSheet()
STYLES.add(
    ParagraphStyle(
        name="TitleCenter",
        parent=STYLES["Title"],
        alignment=TA_CENTER,
        fontSize=20,
        leading=24,
        spaceAfter=10,
    )
)
STYLES.add(
    ParagraphStyle(
        name="Subtitle",
        parent=STYLES["BodyText"],
        alignment=TA_CENTER,
        fontSize=10.5,
        leading=14,
        textColor=colors.HexColor("#4f5b66"),
        spaceAfter=18,
    )
)
STYLES.add(
    ParagraphStyle(
        name="Section",
        parent=STYLES["Heading1"],
        fontSize=15,
        leading=18,
        spaceBefore=12,
        spaceAfter=8,
        textColor=colors.HexColor("#203040"),
    )
)
STYLES.add(
    ParagraphStyle(
        name="Subsection",
        parent=STYLES["Heading2"],
        fontSize=12.5,
        leading=15,
        spaceBefore=9,
        spaceAfter=6,
        textColor=colors.HexColor("#203040"),
    )
)
STYLES.add(
    ParagraphStyle(
        name="Body",
        parent=STYLES["BodyText"],
        fontSize=9.5,
        leading=13.2,
        spaceAfter=7,
    )
)
STYLES.add(
    ParagraphStyle(
        name="Caption",
        parent=STYLES["BodyText"],
        fontSize=8.2,
        leading=10.5,
        textColor=colors.HexColor("#515a63"),
        alignment=TA_CENTER,
        spaceAfter=10,
    )
)
STYLES.add(
    ParagraphStyle(
        name="CodeBlock",
        parent=STYLES["Code"],
        fontName="Courier",
        fontSize=7.6,
        leading=9.2,
        backColor=colors.HexColor("#f1f4f6"),
        borderColor=colors.HexColor("#d8dee4"),
        borderWidth=0.25,
        borderPadding=5,
        spaceBefore=4,
        spaceAfter=8,
    )
)


def build_pdf() -> None:
    ms01 = load_json("IHD_MS01_validation.json")
    ms02 = load_json("IHD_MS02_validation.json")
    ms03 = load_json("IHD_MS03_validation.json")
    derivations = load_json("IHD_MS03_symbolic_derivations.json")
    g14 = derivations["G14_alignment_closure"]
    g15 = derivations["G15_density_of_states"]

    story = [
        Paragraph("IHD MS03 Latest Derivations Report", STYLES["TitleCenter"]),
        Paragraph(
            "Formal closure reductions for the MS01/MS02 open gates, generated from the local reproducible artifacts.",
            STYLES["Subtitle"],
        ),
        Paragraph("Executive Result", STYLES["Section"]),
        para(
            "MS03 derives the strongest equations currently available without adding unsupported physics. "
            "The G14 variance target is reduced to a necessary-and-sufficient Bloch alignment condition. "
            "The G15 spectral-density path is reduced to a formal density-of-states pushforward from the generalized dispersion roots. "
            "The physical source gates remain open because no independent state rule, coefficient functions, or momentum domain have been derived.",
            STYLES["Body"],
        ),
        bullet_list(
            [
                "MS01 remains the base operator-family notebook: 12 PASS, 1 FAIL, 2 OPEN.",
                "MS02 supplies protocol-level reductions: 7 PASS, 0 FAIL, 3 OPEN.",
                "MS03 supplies formal derivations: 7 PASS, 0 FAIL, 3 OPEN.",
                "The H1 first-order interpretation remains rejected by dimensional analysis; H2 remains the dimensionally supported branch.",
            ]
        ),
        Spacer(1, 0.1 * inch),
        *validation_table("MS01", ms01),
        *validation_table("MS02", ms02),
        *validation_table("MS03", ms03),
        PageBreak(),
        Paragraph("G14 Energy-Variance Derivation", STYLES["Section"]),
        para(
            "Let a = p dot n, where p is the Bloch vector of the state and n is the spectral-projector direction. "
            "Then the two branch weights are fixed by the Born rule once rho is supplied.",
            STYLES["Body"],
        ),
        code(f"w_plus = {g14['w_plus']}\nw_minus = {g14['w_minus']}\nVar(E) = {g14['variance']}"),
        para(
            "The closure equation against the target E_star is therefore:",
            STYLES["Body"],
        ),
        code(g14["closure_equation"]),
        para(
            "Solving gives the required state/projector alignment:",
            STYLES["Body"],
        ),
        code("\n".join(g14["required_alignment_solutions"])),
        para(
            "Equivalently, a^2 = 1 - 4*E_star^2/Delta_E^2, so real closure requires Delta_E^2 >= 4*E_star^2. "
            "This closes the algebraic variance-reduction problem, but it does not itself derive the physical state.",
            STYLES["Body"],
        ),
        figure(
            FIG / "IHD_MS03_01_required_bloch_alignment.png",
            "Derived G14 alignment requirement. The curve begins at Delta_E/E_star = 2; beyond that point two alignment branches exist.",
        ),
        Paragraph("Conditional Maximum-Entropy State", STYLES["Subsection"]),
        para(
            "If a maximum-entropy principle is later accepted as the state source, the constrained two-level state has the form below. "
            "This is a mathematical candidate, not a canonical IHD promotion.",
            STYLES["Body"],
        ),
        code(
            "rho_maxent = (I + a*n.sigma)/2\n"
            f"eta = {g14['max_entropy_lagrange_multiplier']}\n"
            f"S(a) = {g14['branch_entropy_given_alignment']}"
        ),
        PageBreak(),
        Paragraph("G15 Spectral-Density Derivation", STYLES["Section"]),
        para(
            "Write x = omega^2 and A(k) = M2 + k^2*K_x. In Pauli-coefficient space the determinant uses the Minkowski contraction "
            "<u,v> = u0*v0 - u_vec dot v_vec.",
            STYLES["Body"],
        ),
        code(
            "C(k) = " + g15["C_of_k"] + "\n"
            "Delta_A(k) = " + g15["Delta_A_of_k"] + "\n"
            "F(x,k) = " + g15["dispersion_polynomial"] + "\n"
            "D(k) = " + g15["discriminant_D_of_k"]
        ),
        para("The two omega^2 branches are:", STYLES["Body"]),
        code("\n".join(g15["omega_squared_roots"])),
        para(
            "The derivative needed for the density of states follows by implicit differentiation of F(x,k)=0.",
            STYLES["Body"],
        ),
        code("dx/dk = " + g15["implicit_dx_dk"]),
        figure(
            FIG / "IHD_MS03_02_discriminant_quadratic_in_k2.png",
            "The discriminant is quadratic in q=k^2 after invariant reduction. These are illustrative invariant geometries, not coefficient fits.",
        ),
        Paragraph("Formal DOS", STYLES["Subsection"]),
        code(g15["density_of_states_d_dimensions"]),
        code(g15["density_of_states_3d"]),
        code(g15["density_of_states_3d_substituted"]),
        para(
            "This derives the formal spectral-density expression. A numerical rho(E) remains unavailable until the coefficient functions and k-domain are derived and the branch roots pass reality and nonnegativity checks.",
            STYLES["Body"],
        ),
        PageBreak(),
        Paragraph("Latest Validation And Conclusions", STYLES["Section"]),
        figure(
            FIG / "IHD_MS03_03_validation_status_summary.png",
            "MS03 validates seven formal derivation gates and keeps three physical-source gates open.",
            width=5.6 * inch,
        ),
        bullet_list(
            [
                "G14 algebraic closure is now derived: the variance target fixes the required alignment a = p dot n.",
                "G14 physical closure still needs an independently justified rho or ensemble principle.",
                "G15 formal spectral density is now derived as a branch-root pushforward.",
                "G15 physical/numerical density still needs source-derived K_t, K_x, M2, and D_k.",
                "No coefficient fitting, hard-coded dispersion, or canonical IHD promotion is made in this report.",
            ]
        ),
    ]

    doc = SimpleDocTemplate(
        str(PDF),
        pagesize=letter,
        rightMargin=0.6 * inch,
        leftMargin=0.6 * inch,
        topMargin=0.62 * inch,
        bottomMargin=0.62 * inch,
        title="IHD MS03 Latest Derivations Report",
        author="Codex",
    )
    doc.build(story, onFirstPage=on_page, onLaterPages=on_page)


if __name__ == "__main__":
    build_pdf()
