"""Read the two published thermal contrasts in Pinker et al. (1993), Figure 2."""

import proteinmt as pmt

# Conditional numbering references for the pMb413 lineage only. See
# myoglobin_contrasts.md for the sources of Met0 and Asn122. Table 1 alone
# cannot establish the complete sequence and processing of each sample.
_WT = (
    "MVLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKTEAEMKASED"
    "LKKHGVTVLTALGAILKKKGHHEAELKPLAQSHATKHKIPIKYLEFISEAIIHVLHSRHP"
    "GNFGADAQGAMNKALELFRKDIAAKYKELGYQG"
)
_V66A = (
    "MVLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKTEAEMKASED"
    "LKKHGATVLTALGAILKKKGHHEAELKPLAQSHATKHKIPIKYLEFISEAIIHVLHSRHP"
    "GNFGADAQGAMNKALELFRKDIAAKYKELGYQG"
)
_L149A = (
    "MVLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKTEAEMKASED"
    "LKKHGVTVLTALGAILKKKGHHEAELKPLAQSHATKHKIPIKYLEFISEAIIHVLHSRHP"
    "GNFGADAQGAMNKALELFRKDIAAKYKEAGYQG"
)


def thermal_records(
    *, assume_construct: bool = False
) -> tuple[pmt.biophysics.FoldingDDG, ...]:
    """Retain the printed values even when the pMb413 assignment is withheld."""

    def form(label, sequence):
        reading = "assumed-pMb413" if assume_construct else "table"
        return pmt.variant.ProteinForm(
            f"Pinker-1993:{reading}:{label}",
            sequence if assume_construct else None,
            "recombinant sperm whale myoglobin, pMb413",
            "assumed retained Met0" if assume_construct else None,
            "heme with cyanide ligand",
        )

    reference = form("WT", _WT)
    # Note e gives the opposite sign to the alternate-minus-WT midpoint shift.
    return tuple(
        pmt.biophysics.review_folding_ddg(
            reference,
            form(label, sequence),
            source=f"doi:10.1002/pro.5560020704 Table 1, {label}, notes d and e",
            kind="measurement",
            states="folded and unfolded myoglobin, two-state thermal fit",
            conditions="Pinker 1993, pH 9.6, WT transition midpoint 82.2 °C",
            process="unfolding",
            order="reference_minus_alternate",
            value=value,
        )
        for label, sequence, value in (
            ("V66A", _V66A, "-0.75 kcal/mol"),
            ("L149A", _L149A, "1.60 kcal/mol"),
        )
    )
