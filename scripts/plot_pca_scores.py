#!/usr/bin/env python3
import argparse
import csv
import re
from pathlib import Path
from itertools import combinations


JAPANESE_FONT_CANDIDATES = [
    "Noto Sans CJK JP",
    "Noto Sans JP",
    "IPAexGothic",
    "IPAGothic",
    "Yu Gothic",
    "Hiragino Sans",
    "TakaoGothic",
]


def _configure_matplotlib_fonts(matplotlib):
    try:
        from matplotlib import font_manager
    except Exception:
        matplotlib.rcParams["axes.unicode_minus"] = False
        return False

    available = {font.name for font in font_manager.fontManager.ttflist}
    for font_name in JAPANESE_FONT_CANDIDATES:
        if font_name in available:
            matplotlib.rcParams["font.family"] = [font_name, "DejaVu Sans"]
            matplotlib.rcParams["axes.unicode_minus"] = False
            return True
    matplotlib.rcParams["axes.unicode_minus"] = False
    return False


def _qc_note_text(high_missing_threshold, use_japanese):
    if use_japanese:
        return "点サイズ: coverage / 赤枠: PCA欠損率 %.0f%%以上" % (high_missing_threshold * 100.0)
    return "Point size: coverage / red outline: PCA missingness >= %.0f%%" % (high_missing_threshold * 100.0)


def _read_scores(path):
    with path.open(errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
    if not rows:
        raise ValueError("pca_scores.tsv has no rows: %s" % path)
    return rows


def _read_variance(path):
    if not path or not path.exists():
        return {}
    values = {}
    with path.open(errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            component = row.get("component")
            explained = row.get("explained_variance")
            if not component or explained in (None, ""):
                continue
            try:
                values[component] = float(explained)
            except ValueError:
                continue
    return values


def _axis_label(component, variance):
    if component in variance:
        return "%s (%.1f%%)" % (component, variance[component] * 100.0)
    return component


def _read_metadata(path, sample_column):
    if not path:
        return {}
    with path.open(errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if sample_column not in (reader.fieldnames or []):
            raise ValueError("metadata TSV に sample列がありません: %s" % sample_column)
        return {row[sample_column]: row for row in reader if row.get(sample_column)}


def _to_float(value):
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    text = text.replace(",", "").rstrip("%").rstrip("X")
    try:
        return float(text)
    except ValueError:
        return None


def _read_sample_qc(path):
    if not path or not path.exists():
        return {}
    rows = _read_metadata(path, "sample")
    qc = {}
    for sample, row in rows.items():
        qc[sample] = {
            "coverage": _to_float(row.get("qualimap_mean_coverage")),
            "mapping_rate": _to_float(row.get("qualimap_mapping_rate")),
        }
    return qc


def _read_missingness(path):
    if not path or not path.exists():
        return {}
    rows = _read_metadata(path, "sample")
    return {sample: _to_float(row.get("missing_rate")) for sample, row in rows.items()}


def _group_values(samples, metadata, color_by):
    if not metadata:
        return []
    groups = []
    for sample in samples:
        row = metadata.get(sample)
        value = row.get(color_by, "") if row else ""
        groups.append(value or "未指定")
    return groups


def _auto_group_value(sample, mode):
    if mode == "prefix":
        match = re.match(r"^(.+?)-\d+_", sample)
        if match:
            return match.group(1)
        return sample.split("_", 1)[0]
    raise ValueError("unknown auto group mode: %s" % mode)


def _auto_group_values(samples, mode):
    return [_auto_group_value(sample, mode) for sample in samples]


def _group_colors(group_count):
    palette = [
        "#0072B2",  # blue
        "#D55E00",  # vermillion
        "#009E73",  # green
        "#CC79A7",  # reddish purple
        "#E69F00",  # orange
        "#56B4E9",  # sky blue
        "#F0E442",  # yellow
        "#000000",  # black
    ]
    if group_count <= len(palette):
        return palette[:group_count]

    import matplotlib.pyplot as plt

    cmap = plt.get_cmap("tab20")
    return [cmap(idx % 20) for idx in range(group_count)]


def _coverage_sizes(samples, sample_qc):
    coverages = [sample_qc.get(sample, {}).get("coverage") for sample in samples]
    numeric = [value for value in coverages if value is not None]
    if not numeric:
        return [64 for _sample in samples]
    min_cov = min(numeric)
    max_cov = max(numeric)
    if max_cov == min_cov:
        return [72 for _sample in samples]
    sizes = []
    for value in coverages:
        if value is None:
            sizes.append(42)
            continue
        scaled = (value - min_cov) / (max_cov - min_cov)
        sizes.append(42 + (scaled ** 0.5) * 110)
    return sizes


def _high_missing_flags(samples, missingness, threshold):
    return [(missingness.get(sample) or 0.0) >= threshold for sample in samples]


def _scatter_by_group(
    ax,
    x_values,
    y_values,
    groups,
    legend_title,
    sizes=None,
    high_missing=None,
    draw_centroids=True,
):
    sizes = sizes or [58 for _value in x_values]
    high_missing = high_missing or [False for _value in x_values]
    if not groups:
        edgecolors = ["#CC3311" if flag else "white" for flag in high_missing]
        linewidths = [1.5 if flag else 0.7 for flag in high_missing]
        ax.scatter(x_values, y_values, s=sizes, alpha=0.9, edgecolors=edgecolors, linewidths=linewidths)
        return

    group_order = []
    seen = set()
    for group in groups:
        if group not in seen:
            seen.add(group)
            group_order.append(group)
    colors = _group_colors(len(group_order))
    for idx, group in enumerate(group_order):
        indices = [row_idx for row_idx, value in enumerate(groups) if value == group]
        edgecolors = ["#CC3311" if high_missing[row_idx] else "white" for row_idx in indices]
        linewidths = [1.5 if high_missing[row_idx] else 0.75 for row_idx in indices]
        ax.scatter(
            [x_values[row_idx] for row_idx in indices],
            [y_values[row_idx] for row_idx in indices],
            s=[sizes[row_idx] for row_idx in indices],
            alpha=0.92,
            edgecolors=edgecolors,
            linewidths=linewidths,
            label=group,
            color=colors[idx],
        )
        if draw_centroids and len(indices) >= 2:
            centroid_x = sum(x_values[row_idx] for row_idx in indices) / len(indices)
            centroid_y = sum(y_values[row_idx] for row_idx in indices) / len(indices)
            ax.scatter(
                [centroid_x],
                [centroid_y],
                marker="X",
                s=130,
                color=colors[idx],
                edgecolors="#111111",
                linewidths=1.0,
                zorder=5,
            )
            ax.annotate(
                group,
                (centroid_x, centroid_y),
                xytext=(5, 5),
                textcoords="offset points",
                fontsize=7,
                fontweight="bold",
            )
    ax.legend(title=legend_title, loc="best", fontsize=8, title_fontsize=9, frameon=True)


def _label_indices(x_values, y_values, label_top_n):
    if label_top_n is None or label_top_n <= 0:
        return []
    ranked = sorted(
        range(len(x_values)),
        key=lambda idx: (x_values[idx] * x_values[idx]) + (y_values[idx] * y_values[idx]),
        reverse=True,
    )
    return ranked[:label_top_n]


def _qc_label_indices(samples, sample_qc, missingness, max_missing_rate, min_coverage):
    indices = []
    for idx, sample in enumerate(samples):
        missing_rate = missingness.get(sample)
        coverage = sample_qc.get(sample, {}).get("coverage")
        if missing_rate is not None and missing_rate >= max_missing_rate:
            indices.append(idx)
        elif coverage is not None and coverage <= min_coverage:
            indices.append(idx)
    return indices


def plot_pca(
    scores_path,
    variance_path,
    out_prefix,
    x_component,
    y_component,
    label_samples,
    metadata_path=None,
    color_by=None,
    sample_column="sample",
    auto_group=None,
    label_top_n=None,
    sample_qc_path=None,
    missingness_path=None,
    label_qc_outliers=False,
    qc_label_max_missing=0.95,
    qc_label_min_coverage=0.10,
    high_missing_threshold=0.90,
    show_centroids=True,
):
    try:
        import matplotlib

        matplotlib.use("Agg")
        has_japanese_font = _configure_matplotlib_fonts(matplotlib)
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise SystemExit(
            "matplotlib が見つかりません。conda/pipで matplotlib を入れてから再実行してください。"
        ) from exc

    rows = _read_scores(scores_path)
    variance = _read_variance(variance_path)
    metadata = _read_metadata(metadata_path, sample_column)
    sample_qc = _read_sample_qc(sample_qc_path)
    missingness = _read_missingness(missingness_path)
    if color_by and metadata:
        first_row = next(iter(metadata.values()))
        if color_by not in first_row:
            raise ValueError("metadata TSV に色分け列がありません: %s" % color_by)
    missing = [component for component in (x_component, y_component) if component not in rows[0]]
    if missing:
        raise ValueError("pca_scores.tsv に列がありません: %s" % ", ".join(missing))

    samples = [row["sample"] for row in rows]
    x_values = [float(row[x_component]) for row in rows]
    y_values = [float(row[y_component]) for row in rows]
    if auto_group:
        groups = _auto_group_values(samples, auto_group)
        legend_title = "group"
    else:
        groups = _group_values(samples, metadata, color_by) if color_by else []
        legend_title = color_by or "group"

    fig, ax = plt.subplots(figsize=(8, 6))
    sizes = _coverage_sizes(samples, sample_qc)
    high_missing = _high_missing_flags(samples, missingness, high_missing_threshold)
    _scatter_by_group(
        ax,
        x_values,
        y_values,
        groups,
        legend_title,
        sizes=sizes,
        high_missing=high_missing,
        draw_centroids=show_centroids,
    )
    ax.axhline(0, color="#999999", linewidth=0.7, zorder=0)
    ax.axvline(0, color="#999999", linewidth=0.7, zorder=0)
    ax.set_xlabel(_axis_label(x_component, variance))
    ax.set_ylabel(_axis_label(y_component, variance))
    ax.set_title("PCA scatter")
    ax.grid(True, color="#dddddd", linewidth=0.6, alpha=0.7)

    if label_samples:
        label_target_indices = list(range(len(samples)))
    else:
        label_target_indices = _label_indices(x_values, y_values, label_top_n)
        if label_qc_outliers:
            label_target_indices = sorted(
                set(label_target_indices).union(
                    _qc_label_indices(samples, sample_qc, missingness, qc_label_max_missing, qc_label_min_coverage)
                )
            )
    for idx in label_target_indices:
        ax.annotate(
            samples[idx],
            (x_values[idx], y_values[idx]),
            xytext=(3, 3),
            textcoords="offset points",
            fontsize=7,
        )

    if sample_qc or missingness:
        ax.text(
            0.01,
            0.01,
            _qc_note_text(high_missing_threshold, has_japanese_font),
            transform=ax.transAxes,
            fontsize=7,
            color="#555555",
            va="bottom",
        )

    fig.tight_layout()
    png_path = Path(str(out_prefix) + ".png")
    pdf_path = Path(str(out_prefix) + ".pdf")
    png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, dpi=220)
    fig.savefig(pdf_path)
    plt.close(fig)
    return png_path, pdf_path


def plot_pca_pairs(
    scores_path,
    variance_path,
    out_dir,
    pc_count,
    label_samples=False,
    metadata_path=None,
    color_by=None,
    sample_column="sample",
    auto_group=None,
    label_top_n=None,
    sample_qc_path=None,
    missingness_path=None,
    label_qc_outliers=False,
    qc_label_max_missing=0.95,
    qc_label_min_coverage=0.10,
    high_missing_threshold=0.90,
    show_centroids=True,
):
    outputs = []
    for left, right in combinations(range(1, pc_count + 1), 2):
        x_component = "PC%d" % left
        y_component = "PC%d" % right
        out_prefix = out_dir / ("pca_%s_%s" % (x_component, y_component))
        outputs.append(
            plot_pca(
                scores_path,
                variance_path,
                out_prefix,
                x_component,
                y_component,
                label_samples,
                metadata_path=metadata_path,
                color_by=color_by,
                sample_column=sample_column,
                auto_group=auto_group,
                label_top_n=label_top_n,
                sample_qc_path=sample_qc_path,
                missingness_path=missingness_path,
                label_qc_outliers=label_qc_outliers,
                qc_label_max_missing=qc_label_max_missing,
                qc_label_min_coverage=qc_label_min_coverage,
                high_missing_threshold=high_missing_threshold,
                show_centroids=show_centroids,
            )
        )
    return outputs


def main():
    parser = argparse.ArgumentParser(description="pca_scores.tsv から PCA 散布図 PNG/PDF を作成します。")
    parser.add_argument("scores", type=Path, help="pca_scores.tsv")
    parser.add_argument(
        "--variance",
        type=Path,
        default=None,
        help="pca_variance.tsv。指定すると軸ラベルに説明率を表示します。",
    )
    parser.add_argument(
        "--out-prefix",
        type=Path,
        default=None,
        help="出力prefix。--all-pairs指定時は出力ディレクトリとして扱います。省略時はpca_scores.tsvと同じ場所に出力します。",
    )
    parser.add_argument("--x", default="PC1", help="X軸のPC列名")
    parser.add_argument("--y", default="PC2", help="Y軸のPC列名")
    parser.add_argument("--label-samples", action="store_true", help="点にサンプル名を表示します。")
    parser.add_argument("--label-top-n", type=int, default=None, help="原点から遠い上位Nサンプルだけにラベルを表示します。")
    parser.add_argument("--metadata", type=Path, default=None, help="sample情報を持つTSV。sample列でpca_scores.tsvと結合します。")
    parser.add_argument("--color-by", default=None, help="metadata TSV内の色分け列名。例: group, population, batch")
    parser.add_argument("--sample-column", default="sample", help="metadata TSV内のsample名列。デフォルト: sample")
    parser.add_argument("--sample-qc", type=Path, default=None, help="sample_qc_summary.tsv。指定するとcoverageを点サイズに反映します。")
    parser.add_argument("--missingness", type=Path, default=None, help="pca_sample_missingness.tsv。指定すると高欠損sampleを赤枠表示します。")
    parser.add_argument("--label-qc-outliers", action="store_true", help="低coverage/高PCA欠損sampleだけサンプル名ラベルを表示します。")
    parser.add_argument("--qc-label-max-missing", type=float, default=0.95, help="このPCA欠損率以上をラベル表示します。")
    parser.add_argument("--qc-label-min-coverage", type=float, default=0.10, help="このcoverage以下をラベル表示します。")
    parser.add_argument("--high-missing-threshold", type=float, default=0.90, help="このPCA欠損率以上を赤枠表示します。")
    parser.add_argument("--no-centroids", action="store_true", help="群ごとの重心マーカーを表示しません。")
    parser.add_argument(
        "--auto-group",
        choices=["prefix"],
        default=None,
        help="metadataなしでsample名から自動色分けします。prefixは PE-AncientHorses-01_S1 -> PE-AncientHorses、ZYJ2_S1 -> ZYJ2 のように解釈します。",
    )
    parser.add_argument(
        "--all-pairs",
        type=int,
        default=None,
        help="PC1から指定PCまでの全ペアをまとめて出力します。例: --all-pairs 4 はPC1-4の6ペアを出力します。",
    )
    args = parser.parse_args()

    variance = args.variance or args.scores.parent / "pca_variance.tsv"
    color_by = args.color_by or ("group" if args.metadata else None)
    if args.all_pairs:
        out_dir = args.out_prefix or args.scores.parent
        for png_path, pdf_path in plot_pca_pairs(
            args.scores,
            variance,
            out_dir,
            args.all_pairs,
            label_samples=args.label_samples,
            metadata_path=args.metadata,
            color_by=color_by,
            sample_column=args.sample_column,
            auto_group=args.auto_group,
            label_top_n=args.label_top_n,
            sample_qc_path=args.sample_qc,
            missingness_path=args.missingness,
            label_qc_outliers=args.label_qc_outliers,
            qc_label_max_missing=args.qc_label_max_missing,
            qc_label_min_coverage=args.qc_label_min_coverage,
            high_missing_threshold=args.high_missing_threshold,
            show_centroids=not args.no_centroids,
        ):
            print("PNG: %s" % png_path)
            print("PDF: %s" % pdf_path)
        return

    out_prefix = args.out_prefix
    if out_prefix is None:
        out_prefix = args.scores.parent / ("pca_%s_%s" % (args.x, args.y))
    png_path, pdf_path = plot_pca(
        args.scores,
        variance,
        out_prefix,
        args.x,
        args.y,
        args.label_samples,
        metadata_path=args.metadata,
        color_by=color_by,
        sample_column=args.sample_column,
        auto_group=args.auto_group,
        label_top_n=args.label_top_n,
        sample_qc_path=args.sample_qc,
        missingness_path=args.missingness,
        label_qc_outliers=args.label_qc_outliers,
        qc_label_max_missing=args.qc_label_max_missing,
        qc_label_min_coverage=args.qc_label_min_coverage,
        high_missing_threshold=args.high_missing_threshold,
        show_centroids=not args.no_centroids,
    )
    print("PNG: %s" % png_path)
    print("PDF: %s" % pdf_path)


if __name__ == "__main__":
    main()
