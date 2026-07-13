from pathlib import Path

from modules import publication_report
from tests.conftest import touch


def test_recommendation_publishable_with_caution():
    sample_metrics = {
        "done_count": 12,
        "median_coverage": 0.25,
    }
    pca_metrics = {
        "has_pca": True,
        "kept_samples": 12,
        "kept_sites": 25000,
        "ld_pruned_sites": 4000,
        "median_missing_rate": 0.55,
    }

    status, conclusion, reasons = publication_report._recommendation(sample_metrics, pca_metrics)

    assert status == "publishable_with_caution"
    assert "論文用" in conclusion
    assert any("f3/f4" in reason for reason in reasons)


def test_recommendation_qc_only_without_pca():
    status, conclusion, reasons = publication_report._recommendation(
        {"done_count": 3},
        {"has_pca": False},
    )

    assert status == "qc_only"
    assert "PCA/MDS" in conclusion
    assert "cohort PCA/MDS出力が見つかりません。" in reasons


def test_build_sample_publication_rows_marks_pca_usable():
    sample_rows = [
        {
            "sample": "S1",
            "data_type": "ancient",
            "done": "true",
            "qualimap_mean_coverage": "0.2",
            "qualimap_total_reads": "1000",
            "qualimap_mapped_reads": "200",
            "qualimap_reference_ge_1x": "5.0",
            "vcf_status": "skipped",
        }
    ]
    missingness_rows = [
        {
            "sample": "S1",
            "missing_rate": "0.4",
            "kept": "true",
        }
    ]

    rows = publication_report._build_sample_publication_rows(sample_rows, missingness_rows)

    assert rows[0]["publication_quality"] == "pca_usable"
    assert rows[0]["include_in_publication"] == "yes"
    assert rows[0]["mapping_rate"] == "20.0%"
    assert "PCA 残存" in rows[0]["qc_notes"]


def test_build_sample_publication_rows_adds_damage_and_authentication_placeholders(tmp_path):
    sample_dir = tmp_path / "S1"
    touch(sample_dir / "mapdamage" / "5pCtoT_freq.txt", b"pos\tfreq\n1\t0.123\n2\t0.050\n")
    touch(sample_dir / "mapdamage" / "3pGtoA_freq.txt", b"pos\tfreq\n1\t0.045\n2\t0.020\n")
    sample_rows = [
        {
            "sample": "S1",
            "data_type": "ancient",
            "done": "true",
            "qualimap_mean_coverage": "0.2",
            "qualimap_duplication_rate": "3.43%",
            "qualimap_median_insert_size": "95",
        }
    ]

    rows = publication_report._build_sample_publication_rows(sample_rows, [], tmp_path)

    assert rows[0]["damage_status"] == "present"
    assert rows[0]["damage_ctot_5p_first"] == "12.30%"
    assert rows[0]["damage_gtoa_3p_first"] == "4.50%"
    assert rows[0]["contamination_status"] == "not_estimated"
    assert "duplicate率 3.43%" in rows[0]["qc_notes"]
    assert "damage 5p C>T 12.30%" in rows[0]["qc_notes"]


def test_modern_sample_rows_mark_damage_as_not_applicable(tmp_path):
    sample_rows = [
        {
            "sample": "M1",
            "data_type": "modern",
            "done": "true",
            "qualimap_mean_coverage": "12.5",
            "qualimap_total_reads": "1000",
            "qualimap_mapped_reads": "900",
            "qualimap_duplication_rate": "8.0%",
            "qualimap_median_insert_size": "320",
        }
    ]

    rows = publication_report._build_sample_publication_rows(sample_rows, [], tmp_path)

    assert rows[0]["damage_status"] == "not_applicable"
    assert rows[0]["contamination_status"] == "not_applicable"
    assert rows[0]["mtdna_haplogroup_status"] == "not_applicable"
    assert "damage指標なし" not in rows[0]["qc_notes"]


def test_pca_interpretation_rows_include_pc_variance():
    rows = publication_report._pca_interpretation_rows(
        {"done_count": 2, "median_coverage": 0.1},
        {
            "kept_samples": 2,
            "kept_sites": 1000,
            "ld_pruned_sites": 200,
            "median_missing_rate": 0.25,
            "pc1": 0.1234,
        },
    )

    assert any(row["metric"] == "PC1_explained" and row["value"] == "12.34%" for row in rows)
    assert any(row["metric"] == "contamination_estimation" for row in rows)


def test_modern_pca_interpretation_uses_modern_checks():
    rows = publication_report._pca_interpretation_rows(
        {"done_count": 10, "median_coverage": 12.0},
        {
            "data_type": "modern",
            "kept_samples": 10,
            "kept_sites": 20000,
            "ld_pruned_sites": 3000,
            "median_missing_rate": 0.05,
        },
    )

    metrics = {row["metric"] for row in rows}
    assert "modern_metadata_check" in metrics
    assert "batch_effect_check" in metrics
    assert "contamination_estimation" not in metrics


def test_modern_recommendation_uses_modern_conclusion():
    status, conclusion, reasons = publication_report._recommendation(
        {"done_count": 12, "median_coverage": 10.0, "median_mapping_rate": 0.9, "median_duplication_rate": 8.0},
        {
            "data_type": "modern",
            "has_pca": True,
            "kept_samples": 12,
            "kept_sites": 25000,
            "ld_pruned_sites": 4000,
            "median_missing_rate": 0.05,
        },
    )

    assert status == "publishable_with_caution"
    assert "現代馬" in conclusion
    assert any("metadata" in reason for reason in reasons)


def test_transversion_comparison_reports_not_run(tmp_path):
    cohort = tmp_path / "cohort"
    cohort.mkdir()

    rows = publication_report._transversion_comparison(cohort)

    assert rows == [
        {
            "metric": "transversion_only_pca",
            "value": "not_run",
            "interpretation": "古DNA damageの影響確認には --pca-transversion-only の追加実行を推奨",
        }
    ]


def test_transversion_comparison_is_not_applicable_for_modern(tmp_path):
    cohort = tmp_path / "cohort"
    cohort.mkdir()
    (cohort / "pca_qc_summary.tsv").write_text("metric\tvalue\ndata_type\tmodern\n")

    rows = publication_report._transversion_comparison(cohort)

    assert rows[0]["value"] == "not_applicable"
    assert "現代馬" in rows[0]["interpretation"]


def test_transversion_comparison_reports_score_stability(tmp_path):
    cohort = tmp_path / "cohort"
    trans = cohort / "transversion_only"
    (cohort / "pca").mkdir(parents=True)
    (trans / "pca").mkdir(parents=True)
    (cohort / "pca_qc_summary.tsv").write_text(
        "metric\tvalue\n"
        "data_type\tancient\n"
        "kept_sites\t100\n"
        "ld_pruned_sites\t50\n"
    )
    (trans / "pca_qc_summary.tsv").write_text(
        "metric\tvalue\n"
        "data_type\tancient\n"
        "kept_sites\t80\n"
        "ld_pruned_sites\t40\n"
    )
    (cohort / "pca" / "pca_scores.tsv").write_text(
        "sample\tPC1\tPC2\n"
        "S1\t1\t1\n"
        "S2\t2\t2\n"
        "S3\t3\t3\n"
    )
    (trans / "pca" / "pca_scores.tsv").write_text(
        "sample\tPC1\tPC2\n"
        "S1\t-1\t1\n"
        "S2\t-2\t2\n"
        "S3\t-3\t3\n"
    )

    rows = publication_report._transversion_comparison(cohort)
    by_metric = {row["metric"]: row for row in rows}

    assert by_metric["standard_vs_transversion_shared_samples"]["value"] == 3
    assert by_metric["standard_vs_transversion_PC1_correlation"]["value"] == "1.000"
    assert by_metric["transversion_stability_judgement"]["value"] == "stable"


def test_removed_and_qc_outlier_rows_are_report_ready(tmp_path):
    cohort = tmp_path / "cohort"
    cohort.mkdir()
    (cohort / "pca_removed_samples.tsv").write_text(
        "sample\tcalled_sites\ttotal_sites\tmissing_rate\treason\n"
        "S1\t10\t100\t0.900000\tsample_missingness_gt_0.850\n"
    )

    removed = publication_report._pca_removed_sample_rows(cohort)
    outliers = publication_report._qc_outlier_rows(
        [
            {
                "sample": "S1",
                "mean_coverage": "0.05",
                "pca_missing_rate": "0.92",
                "publication_quality": "weak",
            }
        ]
    )

    assert removed[0]["missing_rate"] == "90.00%"
    assert outliers[0]["reason"] == "low_coverage, high_missingness"


def test_html_table_uses_japanese_labels():
    html = publication_report._html_table(
        [
            {
                "metric": "contamination_estimation",
                "value": "not_run",
                "interpretation": "追加検証が必要",
            }
        ],
        ["metric", "value", "interpretation"],
    )

    assert "<th>評価項目</th>" in html
    assert "contamination推定" in html
    assert "未実行" in html


def test_figure_html_marks_pca_plots_for_two_column_layout(tmp_path):
    report_dir = tmp_path / "report"
    figures_dir = report_dir / "figures"
    figures_dir.mkdir(parents=True)
    (figures_dir / "pca_PC1_PC2.png").write_bytes(b"png")
    (figures_dir / "sample_mean_coverage.png").write_bytes(b"png")

    html = publication_report._figure_html(
        [
            {
                "figure": "pca_PC1_PC2",
                "file": str(figures_dir / "pca_PC1_PC2.png"),
                "caption": "PCA",
            },
            {
                "figure": "QC-1",
                "file": str(figures_dir / "sample_mean_coverage.png"),
                "caption": "QC",
            },
        ],
        report_dir,
    )

    assert '<figure class="pca-plot">' in html
    assert '<figure class="qc-plot">' in html


def test_figure_html_marks_pca_summary_as_full_width(tmp_path):
    report_dir = tmp_path / "report"
    figures_dir = report_dir / "figures"
    figures_dir.mkdir(parents=True)
    (figures_dir / "pca_summary_grid.png").write_bytes(b"png")

    html = publication_report._figure_html(
        [
            {
                "figure": "PCA summary",
                "file": str(figures_dir / "pca_summary_grid.png"),
                "caption": "PCAまとめ",
            }
        ],
        report_dir,
    )

    assert '<figure class="pca-summary">' in html


def test_figure_html_marks_transversion_pca_as_full_width(tmp_path):
    report_dir = tmp_path / "report"
    figures_dir = report_dir / "figures"
    figures_dir.mkdir(parents=True)
    (figures_dir / "transversion.png").write_bytes(b"png")

    html = publication_report._figure_html(
        [
            {
                "figure": "transversion-only PCA",
                "file": str(figures_dir / "transversion.png"),
                "caption": "古DNA damageの影響を抑えたPCA",
            }
        ],
        report_dir,
    )

    assert '<figure class="pca-summary">' in html


def test_generate_report_figures_adds_single_pca_summary(monkeypatch, tmp_path):
    cohort_dir = tmp_path / "cohort"
    source_dir = cohort_dir / "pca" / "plots"
    source_dir.mkdir(parents=True)
    for name in ("pca_PC1_PC2.png", "pca_PC1_PC3.png"):
        (source_dir / name).write_bytes(b"png")

    def fake_plot_bar(*args, **kwargs):
        return None

    def fake_combine(plt, plot_items, out_path, title):
        out_path.write_bytes(b"combined")
        return out_path

    monkeypatch.setattr(publication_report, "_plot_bar", fake_plot_bar)
    monkeypatch.setattr(publication_report, "_combine_pca_plots", fake_combine)

    figures = publication_report._generate_report_figures(
        object(),
        [],
        [],
        cohort_dir,
        tmp_path / "figures",
    )

    assert [item["figure"] for item in figures] == ["PCA summary"]
    assert Path(figures[0]["file"]).name == "pca_summary_grid.png"


def test_html_report_includes_toc_and_analysis_figures_heading(tmp_path):
    report_dir = tmp_path / "report"
    path = report_dir / "analysis_evaluation_ancient.html"
    report_dir.mkdir()

    publication_report._write_html_report(
        path,
        "ancient horse 解析結果評価レポート",
        "publishable_with_caution",
        "PCAに十分なsample/siteが残っています。",
        ["PCAに残ったサンプル数: 32"],
        {"done_count": 34, "sample_count": 34, "median_coverage": 0.328},
        {"kept_samples": 32, "kept_sites": 24956},
        [],
        [],
        [],
        [],
        [],
        [],
        report_dir,
    )

    html = path.read_text()

    assert "<strong>目次</strong>" in html
    assert 'href="#analysis-figures">解析図</a>' in html
    assert 'href="#qc-outliers">QC注意サンプル</a>' in html
    assert 'href="#pca-removed">PCA除外サンプル</a>' in html
    assert '<h2 id="analysis-figures">解析図</h2>' in html
    assert "論文候補図" not in html


def test_report_stem_includes_project_name_safely():
    assert publication_report._report_stem("ancient") == "analysis_evaluation_ancient"
    assert publication_report._report_stem("modern horse") == "analysis_evaluation_modern_horse"
    assert publication_report._report_stem("../ancient/report") == "analysis_evaluation_ancientreport"


def test_pca_threshold_recommendations_from_matrix(tmp_path):
    cohort = tmp_path / "cohort"
    cohort.mkdir()
    (cohort / "pca_qc_summary.tsv").write_text(
        "metric\tvalue\n"
        "data_type\tancient\n"
        "max_sample_missing\t0.900\n"
        "max_site_missing\t0.900\n"
    )
    (cohort / "pseudohaploid_matrix.tsv").write_text(
        "sample\trs1\trs2\trs3\trs4\n"
        "S1\t0\t1\t0\t1\n"
        "S2\t0\t\t0\t1\n"
        "S3\t\t\t0\t1\n"
    )

    rows = publication_report._pca_threshold_recommendations(
        cohort,
        {"max_sample_missing": 0.9, "max_site_missing": 0.9},
    )

    by_param = {row["parameter"]: row for row in rows}
    assert by_param["pca_max_sample_missing"]["recommended_value"] == "0.500"
    assert by_param["pca_max_sample_missing"]["action"] == "tighten"
    assert by_param["pca_max_site_missing"]["recommended_value"] == "0.700"
    assert "厳しい" in by_param["pca_max_sample_missing"]["interpretation"]


def test_pca_metrics_falls_back_to_qc_summary(tmp_path):
    cohort = tmp_path / "cohort"
    cohort.mkdir()
    (cohort / "pca_qc_summary.tsv").write_text(
        "metric\tvalue\n"
        "kept_samples\t32\n"
        "kept_sites\t24956\n"
        "ld_pruned_sites\t3947\n"
        "data_type\tancient\n"
    )

    metrics = publication_report._pca_metrics(cohort)

    assert metrics["kept_samples"] == 32
    assert metrics["kept_sites"] == 24956
    assert metrics["ld_pruned_sites"] == 3947
    assert metrics["data_type"] == "ancient"


def test_primary_pca_context_uses_completed_transversion_analysis_when_standard_is_missing(tmp_path):
    cohort = tmp_path / "cohort"
    transversion = cohort / "transversion_only"
    (transversion / "pca").mkdir(parents=True)
    (cohort / "pca_qc_summary.tsv").write_text(
        "metric\tvalue\n"
        "data_type\tancient\n"
    )
    (transversion / "pca_qc_summary.tsv").write_text(
        "metric\tvalue\n"
        "data_type\tancient\n"
        "kept_samples\t13\n"
        "kept_sites\t30475\n"
        "ld_pruned_sites\t3969\n"
    )
    (transversion / "pca" / "pca_variance.tsv").write_text(
        "component\texplained_variance\n"
        "PC1\t0.1106\n"
    )

    primary_dir, metrics = publication_report._primary_pca_context(cohort)

    assert primary_dir == transversion
    assert metrics["analysis_variant"] == "transversion_only"
    assert metrics["has_pca"] is True
    assert metrics["kept_samples"] == 13
    assert metrics["kept_sites"] == 30475
    assert metrics["ld_pruned_sites"] == 3969


def test_transversion_primary_pca_produces_pca_verdict_instead_of_qc_only():
    status, conclusion, reasons = publication_report._recommendation(
        {"done_count": 14, "median_coverage": 5.955},
        {
            "data_type": "ancient",
            "analysis_variant": "transversion_only",
            "has_pca": True,
            "kept_samples": 13,
            "kept_sites": 30475,
            "ld_pruned_sites": 3969,
        },
    )

    assert status == "publishable_with_caution"
    assert "transversion-only PCA" in conclusion
    assert "cohort PCA/MDS出力が見つかりません。" not in reasons
    assert "評価対象PCA: transversion-only PCA（通常PCA出力なし）" in reasons


def test_transversion_stability_explains_missing_standard_is_not_transversion_failure(tmp_path):
    cohort = tmp_path / "cohort"
    transversion = cohort / "transversion_only"
    (transversion / "pca").mkdir(parents=True)
    (transversion / "pca" / "pca_scores.tsv").write_text(
        "sample\tPC1\tPC2\n"
        "S1\t1\t1\n"
        "S2\t2\t2\n"
        "S3\t3\t3\n"
    )

    stability = publication_report._transversion_score_stability(cohort, transversion)

    assert stability["judgement"] == "missing_data"
    assert "transversion-only PCA自体の失敗を意味しません" in stability["interpretation"]


def test_analysis_evaluation_report_dashboard_text_is_japanese(tmp_path):
    dashboard = publication_report.AnalysisEvaluationReportDashboard("ancient", tmp_path / "report", enabled=False)

    dashboard.start_step(2, "入力読み込み")
    dashboard.update_context(
        sample_count=34,
        pca_available=True,
        recommendation="publishable_with_caution",
    )

    text = dashboard.render_text()

    assert "analysis evaluation report" in text
    assert "段階" in text
    assert "入力      34 サンプル / PCA出力 あり" in text
    assert "判定      論文利用候補（注意付き）" in text
    assert "開始: 入力読み込み" in text


def test_old_publication_report_names_remain_as_aliases():
    assert publication_report.PublicationReportDashboard is publication_report.AnalysisEvaluationReportDashboard
    assert publication_report.generate_publication_report is publication_report.generate_analysis_evaluation_report


def test_generate_report_figures_uses_english_plot_labels_without_japanese_font(monkeypatch, tmp_path):
    calls = []

    def fake_plot_bar(plt, rows, value_field, title, ylabel, out_path):
        calls.append(
            {
                "value_field": value_field,
                "title": title,
                "ylabel": ylabel,
                "out_path": out_path,
            }
        )
        return out_path

    monkeypatch.setattr(publication_report, "_plot_bar", fake_plot_bar)

    publication_report._generate_report_figures(
        object(),
        [{"sample": "S1", "qualimap_mean_coverage": "0.2"}],
        [{"sample": "S1", "missing_rate": "0.4"}],
        tmp_path / "cohort",
        tmp_path / "figures",
        supports_japanese=False,
    )

    assert calls[0]["title"] == "Mean coverage by sample"
    assert calls[0]["ylabel"] == "Mean coverage (X)"
    assert calls[1]["title"] == "PCA sample missingness"
    assert calls[1]["ylabel"] == "Missing rate"
