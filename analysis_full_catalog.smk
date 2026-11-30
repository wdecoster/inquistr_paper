# Tool comparison on the full Adotto catalog (v1.2.1, ~1.78M loci).
#
# The main workflow (analysis.smk) genotypes the 937,122-locus catalog that TRGT repackaged from an
# older Adotto release (Zenodo 8329210). That catalog shares an exact start and end with only ~7% of
# its loci in the v1.2.1 catalog the adotto/GIAB truth was built on, so the truth is matched by
# overlap and only 518,639 Tier1 loci are scored. This workflow instead derives the catalogs of every
# caller from `adotto.bed.gz` (the v1.2.1 table), so truth and catalog intervals are identical and
# all callers are scored on the same, much larger, locus set.
#
# It is an add-on, not a replacement: every output lives under `full_catalog/`, no rule here
# shares an output with analysis.smk, and the helpers and constants are reused by including
# analysis.smk. To roll back, delete this file and the `full_catalog/` folder.
#
#   snakemake -s analysis_full_catalog.smk --use-conda --cores 8 --rerun-triggers mtime
#   snakemake -s analysis_full_catalog.smk -n          # dry run
#
# Per-chromosome intermediates are in full_catalog/by_chrom/.
# Only replicate 1 is run and nothing here is timed for the paper: runtimes remain those of the
# main workflow. (`/usr/bin/time` files are still written, for information.)

FULL_CATALOG_SOURCE = "adotto.bed.gz"      # Adotto v1.2.1 regions (Zenodo 13987414)
FC = "full_catalog"
FC_CATALOG_BED = f"{FC}/catalog_longtr.bed"    # chrom, start, end, motif (all callers but TRGT)
FC_CATALOG_TRGT = f"{FC}/catalog_trgt.bed"     # same loci, TRGT format (ID/MOTIFS/STRUC)
FC_TECHNOLOGIES = ["pacbio", "ont"]
# Scoring is autosomal, so only chr1-chr22 are genotyped here. TRGT, LongTR (which has no
# --threads) and medaka tandem are scattered per chromosome and their calls gathered afterwards.
FC_CHROMS = [f"chr{n}" for n in range(1, 23)]


rule full_catalog:
    """Target rule: the accuracy table on the full catalog (text and CSV)."""
    input:
        f"{FC}/metrics_accuracy.txt",
        f"{FC}/metrics_accuracy.csv",
        f"{FC}/catalog_summary.txt"


# Defined after the target rule so that it stays the default target; analysis.smk supplies the
# constants (MAX_LOCUS, inquiSTR, ...) and helpers (load_truth_alleles, ...) used below.
include: "analysis.smk"


rule fc_catalog:
    """Catalogs for all callers from the Adotto v1.2.1 table.

    Column 18 of the table is a JSON list of TRF-style annotations per locus. The motif of the
    highest-scoring annotation is taken as the locus motif, which reproduces the motif of the TRGT
    catalog for ~74% of the loci the two share. TRGT needs a STRUC field, and the annotations
    overlap and nest, so a compound structure cannot be assembled: every locus is `(motif)n`, which
    is also what the 937k TRGT catalog uses for every locus.

    Loci off the autosomes (they are not scored), above `MAX_LOCUS` (never scored: the truth is limited to <= 10 kb), without a usable
    annotation, or whose motif holds anything but A/C/G/T are left out of every caller's catalog,
    so each caller is given the same locus set. The numbers dropped are written to the summary.
    """
    input:
        FULL_CATALOG_SOURCE
    output:
        bed = FC_CATALOG_BED,
        trgt = FC_CATALOG_TRGT,
        summary = f"{FC}/catalog_summary.txt"
    params:
        max_locus = MAX_LOCUS
    run:
        import gzip
        import json

        counts = {"total": 0, "not_autosomal": 0, "too_long": 0, "no_annotation": 0, "bad_motif": 0, "kept": 0}
        with gzip.open(input[0], "rt") as source, open(output.bed, "w") as bed, open(output.trgt, "w") as trgt:
            for line in source:
                fields = line.rstrip("\n").split("\t")
                counts["total"] += 1
                chromosome, start, end = fields[0], int(fields[1]), int(fields[2])
                if chromosome not in FC_CHROMS:
                    counts["not_autosomal"] += 1
                    continue
                if end - start > params.max_locus:
                    counts["too_long"] += 1
                    continue
                try:
                    annotations = json.loads(fields[17])
                except (IndexError, ValueError):
                    annotations = []
                if not annotations:
                    counts["no_annotation"] += 1
                    continue
                motif = max(annotations, key=lambda annotation: annotation["score"])["motif"].upper()
                if not motif or set(motif) - set("ACGT"):
                    counts["bad_motif"] += 1
                    continue
                counts["kept"] += 1
                bed.write(f"{chromosome}\t{start}\t{end}\t{motif}\n")
                trgt.write(
                    f"{chromosome}\t{start}\t{end}\t"
                    f"ID={chromosome}_{start}_{end}_{motif};MOTIFS={motif};STRUC=({motif})n\n"
                )

        with open(output.summary, "w") as handle:
            handle.write(f"Source: {input[0]}\n")
            for key, value in counts.items():
                handle.write(f"{key}\t{value}\n")


# ---- Callers (replicate 1) -------------------------------------------------------------

rule fc_inquistr:
    input:
        catalog = FC_CATALOG_BED,
        cram = "{technology}.cram",
        version = "inquiSTR_version.txt"
    output:
        inq = f"{FC}/{{technology}}-inquistr.inq.gz",
        timing = f"{FC}/{{technology}}-inquistr.time"
    wildcard_constraints:
        technology = "|".join(FC_TECHNOLOGIES)
    log:
        f"logs/fc_inquistr_{{technology}}.log"
    params:
        inquiSTR = inquiSTR,
        reference = reference,
        max_locus = MAX_LOCUS,
        # as in the main workflow: --minlen 1 for PacBio, the inquiSTR default (2) for ONT
        minlen = lambda wildcards: f"--minlen {PACBIO_MINLEN}" if wildcards.technology == "pacbio" else ""
    threads: 4
    shell:
        """
        /usr/bin/time -v -o {output.timing} \
        {params.inquiSTR} call {input.cram} \
            {params.minlen} \
            --region-file {input.catalog} \
            --threads {threads} \
            --reference {params.reference} \
            --max-locus {params.max_locus} \
            --noextend 2> {log} | gzip > {output.inq} 2>> {log}
        """


rule fc_split_catalog:
    """One chromosome of each caller catalog, for the scattered callers."""
    input:
        bed = FC_CATALOG_BED,
        trgt = FC_CATALOG_TRGT
    output:
        bed = f"{FC}/by_chrom/catalog_longtr.{{chrom}}.bed",
        trgt = f"{FC}/by_chrom/catalog_trgt.{{chrom}}.bed"
    wildcard_constraints:
        chrom = "|".join(FC_CHROMS)
    shell:
        """
        awk -v c={wildcards.chrom} '$1 == c' {input.bed} > {output.bed}
        awk -v c={wildcards.chrom} '$1 == c' {input.trgt} > {output.trgt}
        """


rule fc_trgt_pacbio:
    input:
        catalog = f"{FC}/by_chrom/catalog_trgt.{{chrom}}.bed",
        cram = "pacbio.cram"
    output:
        vcf = f"{FC}/by_chrom/pacbio-trgt.{{chrom}}.vcf.gz",
        timing = f"{FC}/by_chrom/pacbio-trgt.{{chrom}}.time"
    wildcard_constraints:
        chrom = "|".join(FC_CHROMS)
    log:
        f"logs/fc_trgt_pacbio_{{chrom}}.log"
    params:
        TRGT = "/home/AD/wdecoster/bin/trgt",
        reference = reference,
        prefix = f"{FC}/by_chrom/pacbio-trgt.{{chrom}}"
    threads: 2
    shell:
        """
        /usr/bin/time -v -o {output.timing} \
        {params.TRGT} genotype --genome {params.reference} \
            --repeats {input.catalog} \
            --reads {input.cram} \
            --threads {threads} \
            --output-prefix {params.prefix} &> {log}
        # the spanning-reads BAM is large and not used here
        rm -f {params.prefix}.spanning.bam {params.prefix}.spanning.bam.bai
        """


rule fc_longtr:
    input:
        catalog = f"{FC}/by_chrom/catalog_longtr.{{chrom}}.bed",
        cram = "{technology}.cram"
    output:
        vcf = f"{FC}/by_chrom/{{technology}}-longtr.{{chrom}}.vcf.gz",
        timing = f"{FC}/by_chrom/{{technology}}-longtr.{{chrom}}.time"
    wildcard_constraints:
        technology = "|".join(FC_TECHNOLOGIES),
        chrom = "|".join(FC_CHROMS)
    log:
        f"logs/fc_longtr_{{technology}}_{{chrom}}.log"
    params:
        LongTR = LongTR,
        reference = reference
    threads: 1
    shell:
        """
        /usr/bin/time -v -o {output.timing} \
        {params.LongTR} \
            --bams {input.cram} \
            --fasta {params.reference} \
            --regions {input.catalog} \
            --tr-vcf {output.vcf} &> {log}
        """


rule fc_medaka_ont:
    """medaka tandem on one chromosome of the ONT alignment, as in run_medaka_tandem (medaka >= 2.2.1)."""
    input:
        catalog = f"{FC}/by_chrom/catalog_longtr.{{chrom}}.bed",
        cram = "ont.cram"
    output:
        vcf = f"{FC}/by_chrom/medaka_{{chrom}}/medaka_to_ref.TR.vcf",
        timing = f"{FC}/by_chrom/ont-medaka.{{chrom}}.time"
    wildcard_constraints:
        chrom = "|".join(FC_CHROMS)
    log:
        f"logs/fc_medaka_ont_{{chrom}}.log"
    params:
        medaka = MEDAKA,
        reference = reference,
        sex = "male",  # HG002
        model = f"--model {MEDAKA_MODEL}" if MEDAKA_MODEL else ""
    threads: 2
    conda:
        "/home/AD/wdecoster/inquiSTR_paper/envs/medaka.yml"
    shell:
        """
        outdir=$(dirname {output.vcf})
        rm -rf "$outdir"
        /usr/bin/time -v -o {output.timing} \
        {params.medaka} tandem {params.model} \
            --workers {threads} \
            --sample_name medaka \
            {input.cram} \
            {params.reference} \
            {input.catalog} \
            {params.sex} \
            "$outdir" &> {log}
        """


# ---- Conversion to inquiSTR format, gathering, autosomes ----------------------------------

rule fc_convert_vcf:
    """One chromosome of a TRGT or LongTR VCF to inquiSTR individual-call format."""
    input:
        vcf = f"{FC}/by_chrom/{{technology}}-{{tool}}.{{chrom}}.vcf.gz"
    output:
        inq = f"{FC}/by_chrom/{{technology}}-{{tool}}.{{chrom}}.inq.gz"
    wildcard_constraints:
        technology = "|".join(FC_TECHNOLOGIES),
        tool = "trgt|longtr",
        chrom = "|".join(FC_CHROMS)
    log:
        f"logs/fc_convert_{{technology}}_{{tool}}_{{chrom}}.log"
    params:
        inquiSTR = inquiSTR
    shell:
        """
        {params.inquiSTR} convert {input.vcf} 2> {log} | gzip > {output.inq}
        """


rule fc_convert_medaka:
    input:
        vcf = f"{FC}/by_chrom/medaka_{{chrom}}/medaka_to_ref.TR.vcf"
    output:
        inq = f"{FC}/by_chrom/ont-medaka.{{chrom}}.inq.gz"
    wildcard_constraints:
        chrom = "|".join(FC_CHROMS)
    run:
        medaka_vcf_to_inquistr(input.vcf, output.inq)


rule fc_gather_calls:
    """Concatenate the per-chromosome call sets: metadata and header lines from chr1 only."""
    input:
        lambda wildcards: [f"{FC}/by_chrom/{wildcards.technology}-{wildcards.tool}.{chrom}.inq.gz" for chrom in FC_CHROMS]
    output:
        f"{FC}/{{technology}}-{{tool}}.inq.gz"
    wildcard_constraints:
        technology = "|".join(FC_TECHNOLOGIES),
        tool = "trgt|longtr|medaka"
    run:
        import gzip

        with gzip.open(output[0], "wt") as out:
            for index, path in enumerate(input):
                with gzip.open(path, "rt") as handle:
                    for line in handle:
                        if index and (line.startswith("#") or line.startswith("chromosome\t")):
                            continue
                        out.write(line)


rule fc_autosomal_calls:
    """A call set restricted to chr1-chr22 (see AUTOSOME_AWK), keeping the `#` and header lines."""
    input:
        f"{FC}/{{name}}.inq.gz"
    output:
        f"{FC}/autosomal/{{name}}.inq.gz"
    wildcard_constraints:
        name = r"[^/]+"
    shell:
        """
        zcat {input} | awk '/^#/ || $1 == "chromosome" || {AUTOSOME_AWK}' | gzip > {output}
        """


# ---- Scoring ------------------------------------------------------------------------------
# The truth and the catalog now have identical intervals, so loci are matched on the start
# coordinate (the `inquiSTR benchmark` default) and `--match-overlap` is not used.

rule fc_accuracy:
    """Caller versus the adotto/GIAB HG002 Tier1 truth (autosomes, <= 10 kb)."""
    input:
        truth_bed = AUTOSOMAL_TRUTH,
        genotypes = f"{FC}/autosomal/{{technology}}-{{tool}}.inq.gz",
        version = "inquiSTR_version.txt"
    output:
        txt = f"{FC}/accuracy_{{technology}}-{{tool}}.tsv",
        plot = f"{FC}/accuracy_{{technology}}-{{tool}}.html"
    wildcard_constraints:
        technology = "|".join(FC_TECHNOLOGIES),
        tool = "inquistr|trgt|longtr|medaka"
    log:
        f"logs/fc_accuracy_{{technology}}-{{tool}}.log"
    params:
        inquiSTR = inquiSTR,
        tolerance = 3,
        max_locus = MAX_LOCUS
    shell:
        """
        {params.inquiSTR} benchmark \
            --truth {input.truth_bed} \
            --mode MAX \
            --tier1 \
            --plot {output.plot} \
            --tolerance {params.tolerance} \
            --max-locus {params.max_locus} \
            --test {input.genotypes} \
            > {output.txt} 2> {log}
        """


rule fc_concordance:
    """inquiSTR against another caller (passed as --truth): agreement, not accuracy."""
    input:
        test = f"{FC}/autosomal/{{technology}}-inquistr.inq.gz",
        truth = f"{FC}/autosomal/{{technology}}-{{other}}.inq.gz",
        version = "inquiSTR_version.txt"
    output:
        txt = f"{FC}/concordance_{{technology}}-inquistr_vs_{{other}}.tsv",
        plot = f"{FC}/concordance_{{technology}}-inquistr_vs_{{other}}.html",
        diff_out = f"{FC}/concordance_{{technology}}-inquistr_vs_{{other}}_discrepancies.tsv"
    wildcard_constraints:
        technology = "|".join(FC_TECHNOLOGIES),
        other = "trgt|longtr|medaka"
    log:
        f"logs/fc_concordance_{{technology}}_{{other}}.log"
    params:
        inquiSTR = inquiSTR,
        max_locus = MAX_LOCUS,
        tolerance = 3
    shell:
        """
        {params.inquiSTR} benchmark \
            --test {input.test} \
            --truth {input.truth} \
            --plot {output.plot} \
            --diff-out {output.diff_out} \
            --tolerance {params.tolerance} \
            --max-locus {params.max_locus} \
            > {output.txt} 2> {log}
        """


rule fc_call_rate:
    """Called over targeted loci for one call set.

    Targeted loci are the Tier1 autosomal truth loci (<= 10 kb) that are in the catalog the
    callers were given, i.e. that were ever presented to a caller. Called loci are the targeted
    ones with a genotype (not NaN) in the call set. The match is on the start coordinate, as in
    `inquiSTR benchmark`.
    """
    input:
        truth_bed = ADOTTO_TRUTH,
        catalog = FC_CATALOG_BED,
        genotypes = f"{FC}/{{technology}}-{{tool}}.inq.gz"
    output:
        f"{FC}/call_rate/{{technology}}-{{tool}}.tsv"
    wildcard_constraints:
        technology = "|".join(FC_TECHNOLOGIES),
        tool = "inquistr|trgt|longtr|medaka"
    params:
        max_locus = MAX_LOCUS
    run:
        import pandas as pd

        truth = autosomes_only(load_truth_alleles(input.truth_bed, params.max_locus))
        catalog = autosomes_only(load_catalog_intervals(input.catalog))
        calls = autosomes_only(load_call_alleles(input.genotypes))

        targeted = truth.merge(catalog, on=["chromosome", "begin", "end"], how="inner")
        called = targeted.merge(
            calls.dropna(subset=["call"])[["chromosome", "begin"]].drop_duplicates(),
            on=["chromosome", "begin"], how="inner",
        )
        pd.DataFrame([{
            "technology": wildcards.technology,
            "tool": wildcards.tool,
            "n_truth": len(truth),
            "n_targeted": len(targeted),
            "n_called": len(called),
            "call_rate_percent": 100 * len(called) / len(targeted) if len(targeted) else float("nan"),
        }]).to_csv(output[0], sep="\t", index=False, float_format="%.4f")


rule fc_metrics_accuracy:
    """The accuracy table (text and CSV), the full-catalog counterpart of metrics_accuracy.

    The call rate belongs to the test set (called / targeted against the truth); a caller-versus-
    caller row has no call rate of its own and shows a dash.
    """
    input:
        accuracy = expand(f"{FC}/accuracy_{{pair}}.tsv", pair=[
            "pacbio-inquistr", "ont-inquistr", "pacbio-trgt", "pacbio-longtr", "ont-longtr", "ont-medaka"]),
        concordance = expand(f"{FC}/concordance_{{pair}}.tsv", pair=[
            "pacbio-inquistr_vs_trgt", "pacbio-inquistr_vs_longtr",
            "ont-inquistr_vs_longtr", "ont-inquistr_vs_medaka"]),
        rates = expand(f"{FC}/call_rate/{{pair}}.tsv", pair=[
            "pacbio-inquistr", "ont-inquistr", "pacbio-trgt", "pacbio-longtr", "ont-longtr", "ont-medaka"])
    output:
        txt = f"{FC}/metrics_accuracy.txt",
        csv = f"{FC}/metrics_accuracy.csv"
    run:
        import pandas as pd

        names = {"inquistr": "inquiSTR", "trgt": "TRGT", "longtr": "LongTR", "medaka": "medaka tandem"}
        tech_label = {"pacbio": "PacBio", "ont": "ONT"}

        def rate(technology, tool):
            table = pd.read_csv(f"{FC}/call_rate/{technology}-{tool}.tsv", sep="\t")
            return float(table["call_rate_percent"].iloc[0]), int(table["n_targeted"].iloc[0])

        rows = []
        for technology, tool in [("pacbio", "inquistr"), ("ont", "inquistr"), ("pacbio", "trgt"),
                                 ("pacbio", "longtr"), ("ont", "longtr"), ("ont", "medaka")]:
            metrics = parse_accuracy_percentages(f"{FC}/accuracy_{technology}-{tool}.tsv")
            call_rate, n_targeted = rate(technology, tool)
            rows.append((tech_label[technology], names[tool], "adotto/GIAB", metrics, call_rate, n_targeted))
        for technology, other in [("pacbio", "trgt"), ("pacbio", "longtr"), ("ont", "longtr"), ("ont", "medaka")]:
            metrics = parse_accuracy_percentages(f"{FC}/concordance_{technology}-inquistr_vs_{other}.tsv")
            rows.append((tech_label[technology], "inquiSTR", names[other], metrics, float("nan"), None))

        records = [{
            "technology": technology, "test_set": test, "truth_set": truth,
            "within_3bp_percent": m["within_3bp"], "within_1bp_percent": m["within_1bp"],
            "exact_percent": m["exact"],
            "call_rate_percent": "" if call_rate != call_rate else f"{call_rate:.2f}",
            "n_targeted": "" if n is None else n,
        } for technology, test, truth, m, call_rate, n in rows]
        pd.DataFrame(records).to_csv(output.csv, index=False, float_format="%.2f")

        headers = ["Technology", "Test set", "Truth set", "Within 3 bp", "Within 1 bp", "Exact matches", "Call rate"]
        table = [[r["technology"], r["test_set"], r["truth_set"], f"{r['within_3bp_percent']:.2f}%",
                  f"{r['within_1bp_percent']:.2f}%", f"{r['exact_percent']:.2f}%",
                  f"{r['call_rate_percent']}%" if r["call_rate_percent"] != "" else "-"] for r in records]
        widths = [max(len(str(row[i])) for row in [headers] + table) for i in range(len(headers))]
        fmt = lambda values: " | ".join(str(v).ljust(widths[i]) for i, v in enumerate(values))
        lines = ["Accuracy table, full Adotto catalog", "-----------------------------------",
                 fmt(headers), "-+-".join("-" * w for w in widths)] + [fmt(row) for row in table]
        with open(output.txt, "w") as handle:
            handle.write("\n".join(lines) + "\n")
