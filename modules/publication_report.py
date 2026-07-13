import csv
import html
import logging
import shutil
import sys
import threading
import time
import unicodedata
import warnings
from dataclasses import dataclass
from pathlib import Path
from statistics import median
from typing import Dict, Iterable, List, Optional, Tuple


logger = logging.getLogger(__name__)


STATUS_LABELS = {
    "publishable_with_caution": "論文利用候補（注意付き）",
    "exploratory_only": "探索的解析向け",
    "qc_only": "品質評価のみ",
    "not_recommended": "論文利用は非推奨",
    "pca_usable": "PCA利用可",
    "qc_usable": "QC利用可",
    "weak": "弱い",
    "failed": "失敗",
    "yes": "採用候補",
    "conditional": "条件付き",
    "no": "非推奨",
    "present": "あり",
    "missing": "なし",
    "skipped": "スキップ",
    "not_run": "未実行",
    "not_estimated": "未推定",
    "not_applicable": "対象外",
    "missing_outputs": "出力なし",
    "keep": "維持",
    "relax": "緩める候補",
    "tighten": "厳しくできる",
    "insufficient": "不足",
    "missing_data": "データ不足",
    "standard": "通常PCA",
    "transversion_only": "transversion-only PCA",
    "true": "はい",
    "false": "いいえ",
    "stable": "安定",
    "partly_stable": "一部安定",
    "changed": "変化あり",
    "high_missingness": "高欠損",
    "low_coverage": "低coverage",
}


COLUMN_LABELS = {
    "sample": "サンプル",
    "publication_quality": "品質判定",
    "include_in_publication": "論文利用",
    "mean_coverage": "平均coverage",
    "mapping_rate": "mapping率",
    "duplication_rate": "duplicate率",
    "median_insert_size": "insert中央値",
    "damage_ctot_5p_first": "5' C>T",
    "damage_gtoa_3p_first": "3' G>A",
    "pca_kept": "PCA採用",
    "pca_missing_rate": "PCA欠損率",
    "qc_notes": "QCメモ",
    "metric": "評価項目",
    "value": "値",
    "interpretation": "解釈",
    "parameter": "パラメータ",
    "current_value": "現在値",
    "recommended_value": "推奨候補",
    "action": "提案",
    "kept_at_recommended": "候補値で残る数",
    "target_min_keep": "目標数",
    "basis": "根拠",
    "called_sites": "callable site数",
    "total_sites": "総site数",
    "missing_rate": "欠損率",
    "reason": "理由",
}


METRIC_LABELS = {
    "pca_analysis_basis": "PCA評価対象",
    "successful_samples": "成功サンプル数",
    "median_coverage": "coverage中央値",
    "pca_kept_samples": "PCA採用サンプル数",
    "pca_kept_sites": "PCA採用site数",
    "ld_pruned_sites": "LD pruning後site数",
    "median_pca_missingness": "PCA欠損率中央値",
    "PC1_explained": "PC1説明分散",
    "PC2_explained": "PC2説明分散",
    "PC3_explained": "PC3説明分散",
    "PC4_explained": "PC4説明分散",
    "contamination_estimation": "contamination推定",
    "sex_determination": "性判定",
    "mtdna_haplogroup": "mtDNA haplogroup",
    "f_statistics_qpadm": "f統計/qpAdm",
    "modern_metadata_check": "現代馬metadata確認",
    "modern_outlier_check": "現代馬外れ値確認",
    "batch_effect_check": "バッチ効果確認",
    "transversion_only_pca": "transversion-only PCA",
    "standard_vs_transversion_kept_sites": "通常PCA/transversion-only PCAの採用site数",
    "standard_vs_transversion_ld_pruned_sites": "通常PCA/transversion-only PCAのLD pruning後site数",
    "standard_vs_transversion_PC1_explained": "通常PCA/transversion-only PCAのPC1説明分散",
    "standard_vs_transversion_PC2_explained": "通常PCA/transversion-only PCAのPC2説明分散",
    "standard_vs_transversion_PC3_explained": "通常PCA/transversion-only PCAのPC3説明分散",
    "standard_vs_transversion_PC4_explained": "通常PCA/transversion-only PCAのPC4説明分散",
    "standard_vs_transversion_shared_samples": "通常PCA/transversion-only PCAの共有サンプル数",
    "standard_vs_transversion_PC1_correlation": "通常PCA/transversion-only PCAのPC1座標相関",
    "standard_vs_transversion_PC2_correlation": "通常PCA/transversion-only PCAのPC2座標相関",
    "transversion_stability_judgement": "transversion-only PCA安定性判定",
    "pca_removed_samples": "PCA除外サンプル",
    "qc_outlier_samples": "QC注意サンプル",
}


def _display_value(value: object) -> str:
    text = str(value)
    if "," in text:
        return ", ".join(STATUS_LABELS.get(part.strip(), part.strip()) for part in text.split(","))
    return STATUS_LABELS.get(text, text)


def _column_label(column: str) -> str:
    return COLUMN_LABELS.get(column, column)


def _metric_label(metric: object) -> str:
    text = str(metric)
    return METRIC_LABELS.get(text, text)


def _safe_filename_part(value: object, fallback: str = "project") -> str:
    text = str(value or "").strip()
    chars = []
    for char in text:
        if char.isalnum() or char in ("-", "_", "."):
            chars.append(char)
        elif char.isspace():
            chars.append("_")
    safe = "".join(chars).strip("._-")
    return safe or fallback


def _report_stem(project: object) -> str:
    return "analysis_evaluation_%s" % _safe_filename_part(project)


@dataclass
class ReportPaths:
    report_dir: Path
    figures_dir: Path
    supplements_dir: Path
    html: Path
    pdf: Path
    summary: Path
    sample_qc: Path
    pca_interpretation: Path
    pca_threshold_recommendations: Path
    pca_removed_samples: Path
    qc_outliers: Path
    figure_captions: Path
    manuscript_text: Path


def _display_width(text: str) -> int:
    width = 0
    for char in text:
        width += 2 if unicodedata.east_asian_width(char) in ("F", "W") else 1
    return width


def _screen_line_count(text: str, terminal_width: int) -> int:
    terminal_width = max(1, terminal_width)
    rows = 0
    for line in text.splitlines() or [""]:
        rows += max(1, (_display_width(line) + terminal_width - 1) // terminal_width)
    return rows


def _progress_bar(done: int, total: int, width: int = 30) -> str:
    if total <= 0:
        return "[" + "-" * width + "]"
    filled = int(width * min(done, total) / total)
    return "[" + "#" * filled + "-" * (width - filled) + "]"


def _format_duration(seconds: float) -> str:
    seconds = max(0, int(seconds))
    minutes, sec = divmod(seconds, 60)
    hours, minutes = divmod(minutes, 60)
    if hours:
        return "約 %d時間%d分" % (hours, minutes)
    if minutes:
        return "約 %d分%d秒" % (minutes, sec)
    return "約 %d秒" % sec


def _shorten_middle(text: str, max_width: int) -> str:
    if _display_width(text) <= max_width:
        return text
    if max_width <= 3:
        return "." * max_width
    left = max_width // 2 - 1
    right = max_width - left - 3
    return text[:left] + "..." + text[-right:]


class AnalysisEvaluationReportDashboard:
    """analysis evaluation report 用の固定表示ダッシュボード。"""

    def __init__(
        self,
        project: str,
        report_dir: Path,
        total_steps: int = 7,
        enabled: bool = True,
    ) -> None:
        self.project = project
        self.report_dir = report_dir
        self.total_steps = total_steps
        self.step_index = 0
        self.step_name = "-"
        self.sample_count = 0
        self.pca_status = "確認中"
        self.recommendation = "作成中"
        self.current_output = str(report_dir)
        self.started_at = time.monotonic()
        self.enabled = enabled
        self.events: List[str] = []
        self._rendered_lines = 0
        self._last_rendered_at = 0.0
        self._lock = threading.Lock()
        self._closed = threading.Event()
        self._heartbeat_thread: Optional[threading.Thread] = None
        if self.enabled:
            self._heartbeat_thread = threading.Thread(
                target=self._heartbeat,
                name="analysis-evaluation-report-dashboard-heartbeat",
                daemon=True,
            )
            self._heartbeat_thread.start()

    def _heartbeat(self) -> None:
        while not self._closed.wait(1.0):
            self.render()

    def _add_event_unlocked(self, message: str) -> None:
        self.events.append("%s  %s" % (time.strftime("%H:%M:%S"), message))
        self.events = self.events[-4:]

    def start_step(self, step_index: int, step_name: str) -> None:
        with self._lock:
            self.step_index = step_index
            self.step_name = step_name
            self._add_event_unlocked("開始: %s" % step_name)
            self._render_unlocked(force=True)

    def update_context(
        self,
        *,
        sample_count: Optional[int] = None,
        pca_available: Optional[bool] = None,
        recommendation: Optional[str] = None,
        output: Optional[Path] = None,
    ) -> None:
        with self._lock:
            if sample_count is not None:
                self.sample_count = sample_count
            if pca_available is not None:
                self.pca_status = "あり" if pca_available else "なし"
            if recommendation is not None:
                self.recommendation = _display_value(recommendation)
            if output is not None:
                self.current_output = str(output)
            self._render_unlocked(force=True)

    def finish(self, recommendation: str) -> None:
        with self._lock:
            self.step_index = self.total_steps
            self.step_name = "完了"
            self.recommendation = _display_value(recommendation)
            self._add_event_unlocked("analysis evaluation report 完了")
            self._render_unlocked(force=True)

    def fail(self) -> None:
        with self._lock:
            self.recommendation = "失敗"
            self._add_event_unlocked("analysis evaluation report 失敗")
            self._render_unlocked(force=True)

    def render_text(self) -> str:
        with self._lock:
            return self._render_text_unlocked()

    def render(self, force: bool = False) -> None:
        with self._lock:
            self._render_unlocked(force=force)

    def _render_text_unlocked(self) -> str:
        terminal_width = shutil.get_terminal_size((100, 20)).columns
        name_width = max(18, min(46, terminal_width - 34))
        percent = int(round(self.step_index / self.total_steps * 100)) if self.total_steps else 0
        event_lines = self.events or ["-"]
        lines = [
            "analysis evaluation report",
            "",
            "段階      %s  %3d%%  %d/%d  %s"
            % (
                _progress_bar(self.step_index, self.total_steps),
                percent,
                self.step_index,
                self.total_steps,
                _shorten_middle(self.step_name, name_width),
            ),
            "入力      %d サンプル / PCA出力 %s" % (self.sample_count, self.pca_status),
            "対象      %s" % self.project,
            "判定      %s" % self.recommendation,
            "出力      %s" % _shorten_middle(self.current_output, max(24, terminal_width - 12)),
            "経過時間  %s" % _format_duration(time.monotonic() - self.started_at),
            "",
            "最近のイベント",
        ]
        return "\n".join(lines + ["  %s" % line for line in event_lines])

    def _render_unlocked(self, force: bool = False) -> None:
        if not self.enabled:
            return
        now = time.monotonic()
        if not force and now - self._last_rendered_at < 0.2:
            return
        text = self._render_text_unlocked()
        terminal_width = shutil.get_terminal_size((100, 20)).columns
        if self._rendered_lines:
            sys.stderr.write("\r\033[%dA\033[J" % self._rendered_lines)
        sys.stderr.write(text + "\n")
        sys.stderr.flush()
        self._rendered_lines = _screen_line_count(text, terminal_width)
        self._last_rendered_at = now

    def close(self) -> None:
        self._closed.set()
        if self._heartbeat_thread is not None:
            self._heartbeat_thread.join(timeout=2)
        self.render(force=True)
        if self.enabled:
            sys.stderr.write("\n")
            sys.stderr.flush()


def _read_tsv(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        return []
    with path.open(errors="replace", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write_tsv(path: Path, rows: List[Dict[str, object]], fieldnames: Optional[List[str]] = None) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = []
        for row in rows:
            for key in row:
                if key not in fieldnames:
                    fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fieldnames})
    return path


def _read_metric_tsv(path: Path) -> Dict[str, str]:
    rows = _read_tsv(path)
    metrics: Dict[str, str] = {}
    for row in rows:
        key = row.get("metric") or row.get("component")
        value = row.get("value")
        if value is None:
            value = row.get("explained_variance") or row.get("eigenvalue")
        if key:
            metrics[key] = value or ""
    return metrics


def _to_float(value: object) -> Optional[float]:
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


def _to_int(value: object) -> int:
    number = _to_float(value)
    return int(number) if number is not None else 0


def _format_number(value: Optional[float], digits: int = 2) -> str:
    if value is None:
        return "-"
    return ("%%.%df" % digits) % value


def _format_percent(value: Optional[float], digits: int = 1) -> str:
    if value is None:
        return "-"
    return ("%%.%df%%%%" % digits) % value


def _truthy(value: str) -> bool:
    return str(value).lower() in ("true", "1", "yes", "y")


def _metric_value(primary: Dict[str, str], fallback: Dict[str, str], key: str) -> str:
    return primary.get(key) or fallback.get(key) or ""


def _sample_metrics(sample_rows: List[Dict[str, str]]) -> Dict[str, object]:
    done_rows = [row for row in sample_rows if _truthy(row.get("done", ""))]
    coverages = [
        value
        for value in (_to_float(row.get("qualimap_mean_coverage")) for row in done_rows)
        if value is not None
    ]
    mapped_rates = []
    for row in done_rows:
        total = _to_float(row.get("qualimap_total_reads"))
        mapped = _to_float(row.get("qualimap_mapped_reads"))
        if total and mapped is not None:
            mapped_rates.append(mapped / total)
    ge_1x = [
        value
        for value in (_to_float(row.get("qualimap_reference_ge_1x")) for row in done_rows)
        if value is not None
    ]
    duplication_rates = [
        value
        for value in (_to_float(row.get("qualimap_duplication_rate")) for row in done_rows)
        if value is not None
    ]
    median_insert_sizes = [
        value
        for value in (_to_float(row.get("qualimap_median_insert_size")) for row in done_rows)
        if value is not None
    ]
    return {
        "sample_count": len(sample_rows),
        "done_count": len(done_rows),
        "median_coverage": median(coverages) if coverages else None,
        "max_coverage": max(coverages) if coverages else None,
        "median_mapping_rate": median(mapped_rates) if mapped_rates else None,
        "median_reference_ge_1x": median(ge_1x) if ge_1x else None,
        "median_duplication_rate": median(duplication_rates) if duplication_rates else None,
        "median_insert_size": median(median_insert_sizes) if median_insert_sizes else None,
    }


def _pca_metrics(cohort_dir: Path) -> Dict[str, object]:
    report = _read_metric_tsv(cohort_dir / "pca_report.tsv")
    qc_summary = _read_metric_tsv(cohort_dir / "pca_qc_summary.tsv")
    variance = _read_tsv(cohort_dir / "pca" / "pca_variance.tsv")
    missingness_rows = _read_tsv(cohort_dir / "pca_sample_missingness.tsv")
    missing_rates = [
        value
        for value in (_to_float(row.get("missing_rate")) for row in missingness_rows)
        if value is not None
    ]
    metrics: Dict[str, object] = {
        "has_pca": bool(report or variance),
        "input_samples": _to_int(_metric_value(report, qc_summary, "input_samples")),
        "kept_samples": _to_int(_metric_value(report, qc_summary, "kept_samples")),
        "removed_samples": _to_int(_metric_value(report, qc_summary, "removed_samples")),
        "input_sites": _to_int(_metric_value(report, qc_summary, "input_sites")),
        "kept_sites": _to_int(_metric_value(report, qc_summary, "kept_sites")),
        "ld_pruned_sites": _to_int(_metric_value(report, qc_summary, "ld_pruned_sites")),
        "median_missing_rate": median(missing_rates)
        if missing_rates
        else _to_float(_metric_value(report, qc_summary, "median_missing_rate")),
        "mean_missing_rate": _to_float(_metric_value(report, qc_summary, "mean_missing_rate")),
        "pc1": _to_float(_metric_value(report, qc_summary, "PC1_explained")),
        "pc2": _to_float(_metric_value(report, qc_summary, "PC2_explained")),
        "pc3": _to_float(_metric_value(report, qc_summary, "PC3_explained")),
        "pc4": _to_float(_metric_value(report, qc_summary, "PC4_explained")),
        "transversion_only": _metric_value(report, qc_summary, "transversion_only"),
        "max_sample_missing": _to_float(qc_summary.get("max_sample_missing")),
        "max_site_missing": _to_float(qc_summary.get("max_site_missing")),
        "data_type": qc_summary.get("data_type", ""),
    }
    if variance:
        for row in variance:
            component = row.get("component")
            if component in ("PC1", "PC2", "PC3", "PC4"):
                metrics[component.lower()] = _to_float(row.get("explained_variance"))
    return metrics


def _primary_pca_context(cohort_dir: Path) -> Tuple[Path, Dict[str, object]]:
    """Return the completed PCA analysis that should drive the report verdict.

    Standard PCA remains the default when it is complete. For ancient DNA,
    however, a completed transversion-only analysis is a valid primary result
    when the standard output is absent; treating that case as "PCA missing"
    makes the headline verdict and all sample-level PCA fields misleading.
    """
    standard = _pca_metrics(cohort_dir)
    standard["analysis_variant"] = "standard"
    if standard.get("has_pca") or standard.get("data_type") == "modern":
        return cohort_dir, standard

    transversion_dir = cohort_dir / "transversion_only"
    transversion = _pca_metrics(transversion_dir)
    if transversion.get("has_pca"):
        transversion["analysis_variant"] = "transversion_only"
        return transversion_dir, transversion
    return cohort_dir, standard


def _read_pca_score_map(path: Path) -> Dict[str, Dict[str, float]]:
    rows = _read_tsv(path)
    output: Dict[str, Dict[str, float]] = {}
    for row in rows:
        sample = row.get("sample")
        if not sample:
            continue
        values: Dict[str, float] = {}
        for component in ("PC1", "PC2", "PC3", "PC4"):
            value = _to_float(row.get(component))
            if value is not None:
                values[component] = value
        output[sample] = values
    return output


def _pearson_abs(left: List[float], right: List[float]) -> Optional[float]:
    if len(left) < 3 or len(left) != len(right):
        return None
    left_mean = sum(left) / len(left)
    right_mean = sum(right) / len(right)
    numerator = sum((x - left_mean) * (y - right_mean) for x, y in zip(left, right))
    left_var = sum((x - left_mean) ** 2 for x in left)
    right_var = sum((y - right_mean) ** 2 for y in right)
    if left_var <= 0 or right_var <= 0:
        return None
    return abs(numerator / ((left_var * right_var) ** 0.5))


def _transversion_score_stability(cohort_dir: Path, transversion_dir: Path) -> Dict[str, object]:
    standard_scores = _read_pca_score_map(cohort_dir / "pca" / "pca_scores.tsv")
    transversion_scores = _read_pca_score_map(transversion_dir / "pca" / "pca_scores.tsv")
    shared = sorted(set(standard_scores).intersection(transversion_scores))
    output: Dict[str, object] = {"shared_samples": len(shared)}
    for component in ("PC1", "PC2"):
        left = []
        right = []
        for sample in shared:
            if component in standard_scores[sample] and component in transversion_scores[sample]:
                left.append(standard_scores[sample][component])
                right.append(transversion_scores[sample][component])
        output[component.lower() + "_correlation"] = _pearson_abs(left, right)
    pc1 = output.get("pc1_correlation")
    pc2 = output.get("pc2_correlation")
    correlations = [value for value in (pc1, pc2) if isinstance(value, float)]
    if not standard_scores and transversion_scores:
        output["judgement"] = "missing_data"
        output["interpretation"] = (
            "通常PCA出力がないため座標比較はできません。"
            "これはtransversion-only PCA自体の失敗を意味しません。"
        )
    elif not correlations:
        output["judgement"] = "missing_data"
        output["interpretation"] = "共有サンプルのPCA座標が不足しているため、通常PCAとの安定性は判定できません。"
    elif min(correlations) >= 0.70:
        output["judgement"] = "stable"
        output["interpretation"] = "PC1/PC2の座標相関が高く、主要な分離はtransversion-onlyでも概ね維持されています。"
    elif max(correlations) >= 0.70:
        output["judgement"] = "partly_stable"
        output["interpretation"] = "一部の主成分は維持されていますが、通常PCAとの差もあるためdamageや欠損の影響確認が必要です。"
    else:
        output["judgement"] = "changed"
        output["interpretation"] = "transversion-onlyでPCA配置が大きく変わるため、通常PCAの分離はdamageや低coverageの影響を受けている可能性があります。"
    return output


def _matrix_missingness(matrix_path: Path) -> Tuple[List[float], List[float]]:
    if not matrix_path.exists():
        return [], []
    sample_rates: List[float] = []
    site_missing_counts: List[int] = []
    sample_count = 0
    with matrix_path.open(errors="replace") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, [])
        site_count = max(0, len(header) - 1)
        site_missing_counts = [0 for _ in range(site_count)]
        for row in reader:
            values = row[1:]
            if not values:
                continue
            sample_count += 1
            missing = 0
            for idx, value in enumerate(values[:site_count]):
                if value == "":
                    missing += 1
                    site_missing_counts[idx] += 1
            sample_rates.append(missing / site_count if site_count else 1.0)
    site_rates = [count / sample_count for count in site_missing_counts] if sample_count else []
    return sample_rates, site_rates


def _recommend_threshold_from_candidates(
    rates: List[float],
    candidates: List[float],
    *,
    min_keep: int,
    current: Optional[float],
) -> Tuple[Optional[float], int, str]:
    if not rates:
        return None, 0, "missing_data"
    counts = [(candidate, sum(1 for rate in rates if rate <= candidate)) for candidate in candidates]
    viable = [(candidate, count) for candidate, count in counts if count >= min_keep]
    if viable:
        chosen, count = min(viable, key=lambda item: item[0])
        if current is not None and chosen > current:
            action = "relax"
        elif current is not None and chosen < current:
            action = "tighten"
        else:
            action = "keep"
        return chosen, count, action
    chosen, count = max(counts, key=lambda item: item[1])
    return chosen, count, "insufficient"


def _pca_matrix_path(cohort_dir: Path, data_type: str) -> Path:
    if data_type == "modern":
        return cohort_dir / "modern_genotype_matrix.tsv"
    return cohort_dir / "pseudohaploid_matrix.tsv"


def _pca_threshold_recommendations(cohort_dir: Path, pca_metrics: Dict[str, object]) -> List[Dict[str, object]]:
    qc_summary = _read_metric_tsv(cohort_dir / "pca_qc_summary.tsv")
    data_type = qc_summary.get("data_type", "ancient")
    matrix_path = _pca_matrix_path(cohort_dir, data_type)
    sample_rates, site_rates = _matrix_missingness(matrix_path)
    if not sample_rates:
        missingness_rows = _read_tsv(cohort_dir / "pca_sample_missingness.tsv")
        sample_rates = [
            value
            for value in (_to_float(row.get("missing_rate")) for row in missingness_rows)
            if value is not None
        ]

    current_sample = pca_metrics.get("max_sample_missing")
    current_site = pca_metrics.get("max_site_missing")
    min_sample_keep = max(3, min(10, len(sample_rates))) if sample_rates else 3
    min_site_keep = max(1000, min(10000, len(site_rates))) if site_rates else 1000
    sample_candidates = [0.50, 0.60, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.97, 0.99]
    site_candidates = [0.50, 0.60, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.97, 0.99]
    sample_rec, sample_count, sample_action = _recommend_threshold_from_candidates(
        sample_rates,
        sample_candidates,
        min_keep=min_sample_keep,
        current=current_sample if isinstance(current_sample, float) else None,
    )
    site_rec, site_count, site_action = _recommend_threshold_from_candidates(
        site_rates,
        site_candidates,
        min_keep=min_site_keep,
        current=current_site if isinstance(current_site, float) else None,
    )

    rows = [
        {
            "parameter": "pca_max_sample_missing",
            "current_value": "" if current_sample is None else "%.3f" % float(current_sample),
            "recommended_value": "" if sample_rec is None else "%.3f" % sample_rec,
            "action": sample_action,
            "kept_at_recommended": sample_count,
            "target_min_keep": min_sample_keep,
            "basis": "sample missingness distribution",
            "interpretation": _threshold_interpretation("sample", sample_action, sample_rec, sample_count, min_sample_keep),
        },
        {
            "parameter": "pca_max_site_missing",
            "current_value": "" if current_site is None else "%.3f" % float(current_site),
            "recommended_value": "" if site_rec is None else "%.3f" % site_rec,
            "action": site_action,
            "kept_at_recommended": site_count,
            "target_min_keep": min_site_keep,
            "basis": "site missingness distribution" if site_rates else "matrix_missing",
            "interpretation": _threshold_interpretation("site", site_action, site_rec, site_count, min_site_keep),
        },
    ]
    return rows


def _threshold_interpretation(
    kind: str,
    action: str,
    recommended: Optional[float],
    kept: int,
    target: int,
) -> str:
    label = "サンプル" if kind == "sample" else "site"
    if recommended is None:
        return "%s欠損率の分布が読めないため、自動提案できません。" % label
    value = "%.3f" % recommended
    if action == "keep":
        return "現在値は妥当です。%s欠損率閾値 %.3f で %d 件が目標以上残ります。" % (label, recommended, kept)
    if action == "relax":
        return "%s数を確保するには %.3f 程度まで緩める候補があります（残存 %d / 目標 %d）。" % (
            label,
            recommended,
            kept,
            target,
        )
    if action == "tighten":
        return "現在値より厳しい %.3f でも %s数を確保できます（残存 %d / 目標 %d）。" % (
            recommended,
            label,
            kept,
            target,
        )
    if action == "insufficient":
        return "候補閾値 %.3f でも目標%s数に届きません（残存 %d / 目標 %d）。PCA sitesや入力sampleの見直しを推奨します。" % (
            recommended,
            label,
            kept,
            target,
        )
    return "%s欠損率閾値 %.3f を候補として確認してください。" % (label, recommended)


def _read_damage_values(path: Path) -> List[float]:
    values: List[float] = []
    if not path.exists():
        return values
    with path.open(errors="replace") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            numbers = []
            for token in stripped.replace(",", " ").split():
                value = _to_float(token)
                if value is not None:
                    numbers.append(value)
            if numbers:
                values.append(numbers[-1])
    return values


def _damage_file(mapdamage_dir: Path, pattern: str) -> Optional[Path]:
    matches = sorted(mapdamage_dir.rglob(pattern)) if mapdamage_dir.exists() else []
    return matches[0] if matches else None


def _sample_damage_metrics(mapdamage_dir: Path) -> Dict[str, str]:
    ctot_file = _damage_file(mapdamage_dir, "*5pCtoT*")
    gtoa_file = _damage_file(mapdamage_dir, "*3pGtoA*")
    ctot_values = _read_damage_values(ctot_file) if ctot_file else []
    gtoa_values = _read_damage_values(gtoa_file) if gtoa_file else []

    def _damage_summary(values: List[float]) -> str:
        if not values:
            return ""
        first = values[0]
        if first <= 1.0:
            first *= 100.0
        return _format_percent(first, 2)

    def _max_damage_summary(values: List[float]) -> str:
        if not values:
            return ""
        peak = max(values)
        if peak <= 1.0:
            peak *= 100.0
        return _format_percent(peak, 2)

    return {
        "damage_ctot_5p_first": _damage_summary(ctot_values),
        "damage_gtoa_3p_first": _damage_summary(gtoa_values),
        "damage_ctot_5p_peak": _max_damage_summary(ctot_values),
        "damage_gtoa_3p_peak": _max_damage_summary(gtoa_values),
        "damage_status": "present" if ctot_values or gtoa_values else "missing",
    }


def _transversion_comparison(cohort_dir: Path) -> List[Dict[str, object]]:
    standard = _pca_metrics(cohort_dir)
    if standard.get("data_type") == "modern":
        return [
            {
                "metric": "transversion_only_pca",
                "value": "not_applicable",
                "interpretation": "現代馬では古DNA damage確認が主目的ではないため、通常はtransversion-only PCAを必須評価にしません。",
            }
        ]
    transversion_dir = cohort_dir / "transversion_only"
    if not transversion_dir.exists():
        return [
            {
                "metric": "transversion_only_pca",
                "value": "not_run",
                "interpretation": "古DNA damageの影響確認には --pca-transversion-only の追加実行を推奨",
            }
        ]
    transversion = _pca_metrics(transversion_dir)
    rows: List[Dict[str, object]] = [
        {
            "metric": "transversion_only_pca",
            "value": "present" if transversion.get("has_pca") else "missing_outputs",
            "interpretation": "通常PCAと比較して、C/T・G/A damage由来の分離でないかを確認する",
        },
        {
            "metric": "standard_vs_transversion_kept_sites",
            "value": "%s / %s" % (standard.get("kept_sites", 0), transversion.get("kept_sites", 0)),
            "interpretation": "通常PCA / transversion-only PCA のQC後site数",
        },
        {
            "metric": "standard_vs_transversion_ld_pruned_sites",
            "value": "%s / %s" % (standard.get("ld_pruned_sites", 0), transversion.get("ld_pruned_sites", 0)),
            "interpretation": "通常PCA / transversion-only PCA のLD pruning後site数",
        },
    ]
    for pc in ("pc1", "pc2", "pc3", "pc4"):
        if standard.get(pc) is not None or transversion.get(pc) is not None:
            rows.append(
                {
                    "metric": "standard_vs_transversion_%s_explained" % pc.upper(),
                    "value": "%s / %s"
                    % (
                        _format_percent(float(standard[pc]) * 100.0, 2) if standard.get(pc) is not None else "-",
                        _format_percent(float(transversion[pc]) * 100.0, 2)
                        if transversion.get(pc) is not None
                        else "-",
                    ),
                    "interpretation": "通常PCA / transversion-only PCA の説明分散比較",
                }
            )
    stability = _transversion_score_stability(cohort_dir, transversion_dir)
    rows.extend(
        [
            {
                "metric": "standard_vs_transversion_shared_samples",
                "value": stability.get("shared_samples", 0),
                "interpretation": "通常PCAとtransversion-only PCAの両方に含まれるサンプル数",
            },
            {
                "metric": "standard_vs_transversion_PC1_correlation",
                "value": _format_number(stability.get("pc1_correlation"), 3),
                "interpretation": "共有サンプルにおけるPC1座標の絶対相関。符号反転の可能性があるため絶対値で評価する。",
            },
            {
                "metric": "standard_vs_transversion_PC2_correlation",
                "value": _format_number(stability.get("pc2_correlation"), 3),
                "interpretation": "共有サンプルにおけるPC2座標の絶対相関。符号反転の可能性があるため絶対値で評価する。",
            },
            {
                "metric": "transversion_stability_judgement",
                "value": stability.get("judgement", "missing_data"),
                "interpretation": stability.get("interpretation", ""),
            },
        ]
    )
    return rows


def _recommendation(sample_metrics: Dict[str, object], pca_metrics: Dict[str, object]) -> Tuple[str, str, List[str]]:
    data_type = str(pca_metrics.get("data_type") or "")
    done = int(sample_metrics.get("done_count") or 0)
    median_cov = sample_metrics.get("median_coverage")
    median_mapping = sample_metrics.get("median_mapping_rate")
    median_dup = sample_metrics.get("median_duplication_rate")
    kept_samples = int(pca_metrics.get("kept_samples") or 0)
    kept_sites = int(pca_metrics.get("kept_sites") or 0)
    ld_sites = int(pca_metrics.get("ld_pruned_sites") or 0)
    median_missing = pca_metrics.get("median_missing_rate")
    has_pca = bool(pca_metrics.get("has_pca"))
    analysis_variant = str(pca_metrics.get("analysis_variant") or "standard")
    pca_label = "transversion-only PCA" if analysis_variant == "transversion_only" else "PCA"
    reasons: List[str] = []

    if done == 0:
        return "not_recommended", "解析成功sampleがないため、論文用データとして判断できません。", [
            "sample_qc_summary.tsv に成功sampleがありません。"
        ]

    if not has_pca:
        if data_type == "modern":
            return "qc_only", "現代馬サンプルの品質評価は可能ですが、集団遺伝学的判断にはPCA/MDS以降の解析が必要です。", [
                "cohort PCA/MDS出力が見つかりません。",
                "現代馬ではcoverage、mapping率、duplicate率、外れ値確認、既知集団metadataとの照合を重視してください。",
            ]
        return "qc_only", "サンプル品質の報告は可能ですが、集団遺伝学的解釈にはPCA/MDS以降の解析が必要です。", [
            "cohort PCA/MDS出力が見つかりません。",
            "論文本文では品質評価までに留め、集団関係の主張は避けてください。",
        ]

    if data_type == "modern":
        if kept_samples >= 10 and kept_sites >= 10000 and ld_sites >= 1000:
            status = "publishable_with_caution"
            conclusion = "現代馬のPCAに十分なサンプル数とsite数が残っており、既知集団metadataと照合すれば論文用の集団遺伝学的結果として使用できます。"
        elif kept_samples >= 3 and kept_sites >= 1000:
            status = "exploratory_only"
            conclusion = "現代馬PCAは可能ですが、サンプル数またはsite数が限定的なため、探索的結果として扱うべきです。"
        else:
            status = "not_recommended"
            conclusion = "現代馬PCAに残ったサンプル数またはsite数が少なく、現状のまま論文で集団差や系統関係を主張するのは弱いです。"
        reasons.append("現代馬評価ではdamage指標より、coverage、mapping率、duplicate率、PCA欠損率、外れ値、metadata整合性を重視します。")
    elif kept_samples >= 10 and kept_sites >= 10000 and ld_sites >= 1000:
        status = "publishable_with_caution"
        conclusion = "%sに十分なsample/siteが残っており、論文用の予備的な集団遺伝学的結果として使用できます。" % pca_label
    elif kept_samples >= 3 and kept_sites >= 1000:
        status = "exploratory_only"
        conclusion = "%sは可能ですが、サンプル数またはsite数が限定的なため、探索的結果として扱うべきです。" % pca_label
    else:
        status = "not_recommended"
        conclusion = "%sに残ったsample/siteが少なく、現状のまま論文で集団遺伝学的主張を行うのは弱いです。" % pca_label

    if analysis_variant == "transversion_only":
        reasons.append("評価対象PCA: transversion-only PCA（通常PCA出力なし）")
    reasons.append("PCAに残ったサンプル数: %d" % kept_samples)
    reasons.append("PCAに残ったsite数: %d" % kept_sites)
    reasons.append("LD pruning後のsite数: %d" % ld_sites)
    if median_cov is not None:
        reasons.append("coverage中央値: %.4fX" % float(median_cov))
    if median_mapping is not None:
        reasons.append("mapping率中央値: %.2f%%" % (float(median_mapping) * 100.0))
    if median_dup is not None:
        reasons.append("duplicate率中央値: %.2f%%" % float(median_dup))
    if median_missing is not None:
        reasons.append("PCA欠損率中央値: %.2f%%" % (float(median_missing) * 100.0))
    if data_type == "modern":
        reasons.append("PCAだけでは集団史の強い結論には不十分なため、metadata、外れ値確認、必要に応じてf3/f4 statisticsやqpAdmで検証してください。")
    else:
        reasons.append("PCAだけでは集団史の強い結論には不十分なため、f3/f4 statisticsやqpAdmでの検証を推奨します。")
    return status, conclusion, reasons


def _quality_tier(row: Dict[str, str], missing_by_sample: Dict[str, Dict[str, str]]) -> Tuple[str, str, str]:
    sample = row.get("sample", "")
    done = _truthy(row.get("done", ""))
    coverage = _to_float(row.get("qualimap_mean_coverage"))
    total = _to_float(row.get("qualimap_total_reads"))
    mapped = _to_float(row.get("qualimap_mapped_reads"))
    mapping_rate = (mapped / total) if total and mapped is not None else None
    missing_row = missing_by_sample.get(sample, {})
    kept = missing_row.get("kept", "")
    missing_rate = _to_float(missing_row.get("missing_rate"))

    notes = []
    if not done:
        return "failed", "no", "pipeline未完了"
    if coverage is None:
        notes.append("coverage不明")
    elif coverage >= 1.0:
        notes.append("coverage良好")
    elif coverage >= 0.05:
        notes.append("低カバレッジだが古DNAの探索解析には利用候補")
    else:
        notes.append("coverageがかなり低い")
    if mapping_rate is not None:
        notes.append("mapping率 %.1f%%" % (mapping_rate * 100.0))
    if row.get("qualimap_duplication_rate"):
        notes.append("duplicate率 %s" % row.get("qualimap_duplication_rate"))
    if row.get("qualimap_median_insert_size"):
        notes.append("fragment/insert中央値 %s bp" % row.get("qualimap_median_insert_size"))
    if row.get("damage_status") == "present":
        damage_bits = []
        if row.get("damage_ctot_5p_first"):
            damage_bits.append("5p C>T %s" % row.get("damage_ctot_5p_first"))
        if row.get("damage_gtoa_3p_first"):
            damage_bits.append("3p G>A %s" % row.get("damage_gtoa_3p_first"))
        notes.append("damage " + " / ".join(damage_bits))
    elif row.get("data_type") == "ancient":
        notes.append("damage指標なし")
    if kept:
        notes.append("PCA %s" % ("残存" if _truthy(kept) else "除外"))
    if missing_rate is not None:
        notes.append("PCA欠損 %.1f%%" % (missing_rate * 100.0))

    if kept and _truthy(kept):
        return "pca_usable", "yes", "; ".join(notes)
    if coverage is not None and coverage >= 0.05:
        return "qc_usable", "conditional", "; ".join(notes)
    return "weak", "no", "; ".join(notes)


def _build_sample_publication_rows(
    sample_rows: List[Dict[str, str]],
    missingness_rows: List[Dict[str, str]],
    results_dir: Optional[Path] = None,
) -> List[Dict[str, object]]:
    missing_by_sample = {row.get("sample", ""): row for row in missingness_rows if row.get("sample")}
    output = []
    for row in sample_rows:
        row = dict(row)
        if results_dir is not None and row.get("sample"):
            row.update(_sample_damage_metrics(results_dir / row["sample"] / "mapdamage"))
        tier, include, notes = _quality_tier(row, missing_by_sample)
        total = _to_float(row.get("qualimap_total_reads"))
        mapped = _to_float(row.get("qualimap_mapped_reads"))
        mapping_rate = (mapped / total) if total and mapped is not None else None
        missing_row = missing_by_sample.get(row.get("sample", ""), {})
        output.append(
            {
                "sample": row.get("sample", ""),
                "data_type": row.get("data_type", ""),
                "done": row.get("done", ""),
                "publication_quality": tier,
                "include_in_publication": include,
                "mean_coverage": row.get("qualimap_mean_coverage", ""),
                "mapping_rate": _format_percent(mapping_rate * 100.0 if mapping_rate is not None else None),
                "reference_ge_1x": row.get("qualimap_reference_ge_1x", ""),
                "duplication_rate": row.get("qualimap_duplication_rate", ""),
                "mean_insert_size": row.get("qualimap_mean_insert_size", ""),
                "median_insert_size": row.get("qualimap_median_insert_size", ""),
                "damage_status": "not_applicable" if row.get("data_type") == "modern" else row.get("damage_status", ""),
                "damage_ctot_5p_first": "not_applicable" if row.get("data_type") == "modern" else row.get("damage_ctot_5p_first", ""),
                "damage_gtoa_3p_first": "not_applicable" if row.get("data_type") == "modern" else row.get("damage_gtoa_3p_first", ""),
                "damage_ctot_5p_peak": "not_applicable" if row.get("data_type") == "modern" else row.get("damage_ctot_5p_peak", ""),
                "damage_gtoa_3p_peak": "not_applicable" if row.get("data_type") == "modern" else row.get("damage_gtoa_3p_peak", ""),
                "pca_kept": missing_row.get("kept", ""),
                "pca_missing_rate": missing_row.get("missing_rate", ""),
                "vcf_status": row.get("vcf_status", ""),
                "contamination_status": "not_applicable" if row.get("data_type") == "modern" else "not_estimated",
                "sex_status": "not_estimated",
                "mtdna_haplogroup_status": "not_applicable" if row.get("data_type") == "modern" else "not_estimated",
                "qc_notes": notes,
            }
        )
    return output


def _configure_matplotlib_fonts(matplotlib: object) -> bool:
    font_candidates = [
        "Noto Sans CJK JP",
        "Noto Sans JP",
        "IPAexGothic",
        "IPAGothic",
        "TakaoGothic",
        "Yu Gothic",
        "Hiragino Sans",
        "Hiragino Kaku Gothic Pro",
        "Meiryo",
    ]
    available_fonts = {font.name for font in matplotlib.font_manager.fontManager.ttflist}
    for font_name in font_candidates:
        if font_name in available_fonts:
            matplotlib.rcParams["font.family"] = [font_name]
            matplotlib.rcParams["axes.unicode_minus"] = False
            return True
    matplotlib.rcParams["font.family"] = ["DejaVu Sans"]
    matplotlib.rcParams["axes.unicode_minus"] = False
    return False


def _require_report_dependencies() -> Tuple[object, object, bool]:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.font_manager
        import matplotlib.pyplot as plt
        supports_japanese = _configure_matplotlib_fonts(matplotlib)
    except ImportError as exc:
        raise RuntimeError("analysis evaluation report には matplotlib が必要です。conda/pipで matplotlib を入れてください。") from exc
    try:
        from weasyprint import HTML
    except ImportError as exc:
        raise RuntimeError("analysis evaluation report には weasyprint が必要です。conda/pipで weasyprint を入れてください。") from exc
    return plt, HTML, supports_japanese


def _plot_bar(
    plt: object,
    rows: List[Dict[str, str]],
    value_field: str,
    title: str,
    ylabel: str,
    out_path: Path,
) -> Optional[Path]:
    values = []
    labels = []
    for row in rows:
        value = _to_float(row.get(value_field))
        if value is None:
            continue
        labels.append(row.get("sample", ""))
        values.append(value)
    if not values:
        return None
    order = sorted(range(len(values)), key=lambda idx: values[idx], reverse=True)
    values = [values[idx] for idx in order]
    labels = [labels[idx] for idx in order]
    fig_width = max(8, min(18, len(values) * 0.35))
    fig, ax = plt.subplots(figsize=(fig_width, 4.8))
    ax.bar(range(len(values)), values, color="#0072B2")
    ax.set_title(title)
    ax.set_ylabel(ylabel)
    ax.set_xticks(range(len(values)))
    ax.set_xticklabels(labels, rotation=80, ha="right", fontsize=7)
    ax.grid(axis="y", color="#dddddd", linewidth=0.6)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Glyph .* missing from font.*", category=UserWarning)
        fig.tight_layout()
        fig.savefig(out_path, dpi=180)
    plt.close(fig)
    return out_path


def _combine_pca_plots(
    plt: object,
    plot_items: List[Dict[str, str]],
    out_path: Path,
    title: str,
) -> Optional[Path]:
    if not plot_items:
        return None
    cols = 2 if len(plot_items) > 1 else 1
    rows = (len(plot_items) + cols - 1) // cols
    fig_width = 9.6 if cols == 2 else 5.2
    fig_height = 3.7 * rows
    fig, axes = plt.subplots(rows, cols, figsize=(fig_width, fig_height))
    if not isinstance(axes, (list, tuple)):
        try:
            axes_list = list(axes.ravel())
        except AttributeError:
            axes_list = [axes]
    else:
        axes_list = list(axes)

    for ax, item in zip(axes_list, plot_items):
        image = plt.imread(item["file"])
        ax.imshow(image)
        ax.set_title(item.get("panel", item.get("figure", "")), fontsize=9, pad=4)
        ax.axis("off")
    for ax in axes_list[len(plot_items):]:
        ax.axis("off")

    fig.suptitle(title, fontsize=12)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Glyph .* missing from font.*", category=UserWarning)
        fig.tight_layout(rect=(0, 0, 1, 0.96))
        fig.savefig(out_path, dpi=180)
    plt.close(fig)
    return out_path


def _generate_report_figures(
    plt: object,
    sample_rows: List[Dict[str, str]],
    missingness_rows: List[Dict[str, str]],
    cohort_dir: Path,
    figures_dir: Path,
    supports_japanese: bool = True,
) -> List[Dict[str, str]]:
    figures_dir.mkdir(parents=True, exist_ok=True)
    figures = []
    coverage = _plot_bar(
        plt,
        sample_rows,
        "qualimap_mean_coverage",
        "サンプルごとの平均coverage" if supports_japanese else "Mean coverage by sample",
        "平均coverage (X)" if supports_japanese else "Mean coverage (X)",
        figures_dir / "sample_mean_coverage.png",
    )
    if coverage:
        figures.append(
            {
                "figure": "QC-1",
                "file": str(coverage),
                "caption": "サンプルごとの平均カバレッジ。低カバレッジのサンプルはPCAで欠損率が高くなりやすい。",
            }
        )
    missing = _plot_bar(
        plt,
        missingness_rows,
        "missing_rate",
        "PCAサンプル欠損率" if supports_japanese else "PCA sample missingness",
        "欠損率" if supports_japanese else "Missing rate",
        figures_dir / "pca_sample_missingness.png",
    )
    if missing:
        figures.append(
            {
                "figure": "QC-2",
                "file": str(missing),
                "caption": "PCA行列におけるサンプルごとの欠損率。除外サンプルの原因確認に使う。",
            }
        )

    source_plot_dir = cohort_dir / "pca" / "plots"
    pca_plot_items = []
    for name in (
        "pca_PC1_PC2.png",
        "pca_PC1_PC3.png",
        "pca_PC2_PC3.png",
        "pca_PC3_PC4.png",
    ):
        source = source_plot_dir / name
        if not source.exists():
            continue
        dest = figures_dir / name
        shutil.copyfile(source, dest)
        panel = name.replace("pca_", "").replace(".png", "").replace("_", "/")
        pca_plot_items.append(
            {
                "figure": name.replace(".png", ""),
                "file": str(dest),
                "panel": panel,
            }
        )
    pca_summary = _combine_pca_plots(
        plt,
        pca_plot_items,
        figures_dir / "pca_summary_grid.png",
        "PCA scatter summary" if not supports_japanese else "PCA散布図まとめ",
    )
    if pca_summary:
        figures.append(
            {
                "figure": "PCA summary",
                "file": str(pca_summary),
                "caption": "PC1-4の主要なPCA散布図を1枚にまとめた図。群分離、外れ値、coverage/欠損率由来の影響を確認する。",
            }
        )
    transversion_plot = cohort_dir / "transversion_only" / "pca" / "plots" / "pca_PC1_PC2.png"
    if transversion_plot.exists():
        dest = figures_dir / "transversion_only_pca_PC1_PC2.png"
        shutil.copyfile(transversion_plot, dest)
        figures.append(
            {
                "figure": "transversion-only PCA",
                "file": str(dest),
                "caption": "transversion-only PCA。古DNA damage由来のC/T・G/A変化に依存した分離でないかを確認する。",
            }
        )
    return figures


def _html_table(rows: List[Dict[str, object]], columns: List[str], limit: int = 20) -> str:
    if not rows:
        return "<p>該当データなし</p>"
    header = "".join("<th>%s</th>" % html.escape(_column_label(col)) for col in columns)
    body_rows = []
    for row in rows[:limit]:
        cells = []
        for col in columns:
            value = row.get(col, "")
            if col == "metric":
                value = _metric_label(value)
            else:
                value = _display_value(value)
            cells.append("<td>%s</td>" % html.escape(str(value)))
        body_rows.append(
            "<tr>%s</tr>" % "".join(cells)
        )
    return "<table><thead><tr>%s</tr></thead><tbody>%s</tbody></table>" % (header, "".join(body_rows))


def _pca_removed_sample_rows(cohort_dir: Path) -> List[Dict[str, object]]:
    rows = []
    for row in _read_tsv(cohort_dir / "pca_removed_samples.tsv"):
        missing = _to_float(row.get("missing_rate"))
        rows.append(
            {
                "sample": row.get("sample", ""),
                "called_sites": row.get("called_sites", ""),
                "total_sites": row.get("total_sites", ""),
                "missing_rate": _format_percent(missing * 100.0, 2) if missing is not None else "",
                "reason": row.get("reason", ""),
            }
        )
    return rows


def _qc_outlier_rows(sample_publication_rows: List[Dict[str, object]]) -> List[Dict[str, object]]:
    rows = []
    for row in sample_publication_rows:
        coverage = _to_float(row.get("mean_coverage"))
        missing = _to_float(row.get("pca_missing_rate"))
        reasons = []
        if coverage is not None and coverage <= 0.10:
            reasons.append("low_coverage")
        if missing is not None and missing >= 0.90:
            reasons.append("high_missingness")
        if not reasons:
            continue
        rows.append(
            {
                "sample": row.get("sample", ""),
                "mean_coverage": row.get("mean_coverage", ""),
                "pca_missing_rate": _format_percent(missing * 100.0, 2) if missing is not None else "",
                "publication_quality": row.get("publication_quality", ""),
                "reason": ", ".join(reasons),
            }
        )
    return rows


def _figure_html(figures: List[Dict[str, str]], report_dir: Path) -> str:
    blocks = []
    for item in figures:
        path = Path(item["file"])
        rel = path.relative_to(report_dir)
        figure_name = item.get("figure", "図")
        if figure_name in ("PCA summary", "transversion-only PCA"):
            figure_class = "pca-summary"
        elif str(figure_name).startswith("pca_") or "PCA" in str(figure_name):
            figure_class = "pca-plot"
        else:
            figure_class = "qc-plot"
        blocks.append(
            '<figure class="%s"><img src="%s"><figcaption><strong>%s.</strong> %s</figcaption></figure>'
            % (
                figure_class,
                html.escape(str(rel)),
                html.escape(figure_name),
                html.escape(item.get("caption", "")),
            )
        )
    return "\n".join(blocks) if blocks else "<p>PCA/品質図は生成されませんでした。</p>"


def _write_manuscript_text(
    path: Path,
    title: str,
    status: str,
    conclusion: str,
    reasons: List[str],
    sample_metrics: Dict[str, object],
    pca_metrics: Dict[str, object],
) -> Path:
    lines = [
        "# %s" % title,
        "",
        "## 解析結果評価",
        "",
        "- 判定: %s (`%s`)" % (STATUS_LABELS.get(status, status), status),
        "- 結論: %s" % conclusion,
        "",
        "## 本文ドラフト",
        "",
        "本解析では、%dサンプルのうち%dサンプルがパイプラインを完了した。" % (
            int(sample_metrics.get("sample_count") or 0),
            int(sample_metrics.get("done_count") or 0),
        ),
        "成功サンプルのカバレッジ中央値は%sXであった。" % _format_number(sample_metrics.get("median_coverage"), 4),
    ]
    if pca_metrics.get("has_pca"):
        analysis_variant = str(pca_metrics.get("analysis_variant") or "standard")
        pca_label = "transversion-only PCA" if analysis_variant == "transversion_only" else "cohort PCA/MDS"
        if pca_metrics.get("data_type") == "modern":
            lines.append(
                "本レポートは現代馬用の評価として、古DNA damage認証ではなく、coverage、mapping率、duplicate率、PCA欠損率、外れ値、metadata整合性を中心に判断した。"
            )
        lines.extend(
            [
                "%sでは、%dサンプル、%d siteがQC後に残り、LD pruning後のsite数は%dであった。"
                % (
                    pca_label,
                    int(pca_metrics.get("kept_samples") or 0),
                    int(pca_metrics.get("kept_sites") or 0),
                    int(pca_metrics.get("ld_pruned_sites") or 0),
                ),
                "PCAに基づく集団遺伝学的解釈は予備的であり、論文で強い集団史を主張する場合はf3/f4 statisticsまたはqpAdmによる検証が必要である。",
            ]
        )
    else:
        lines.append("cohort PCA/MDS出力がないため、本報告ではサンプル品質評価までを主な判断材料とした。")
    lines.extend(["", "## 判断理由", ""])
    lines.extend("- %s" % reason for reason in reasons)
    path.write_text("\n".join(lines) + "\n")
    return path


def _write_html_report(
    path: Path,
    title: str,
    status: str,
    conclusion: str,
    reasons: List[str],
    sample_metrics: Dict[str, object],
    pca_metrics: Dict[str, object],
    sample_publication_rows: List[Dict[str, object]],
    pca_interpretation_rows: List[Dict[str, object]],
    threshold_rows: List[Dict[str, object]],
    removed_sample_rows: List[Dict[str, object]],
    qc_outlier_rows: List[Dict[str, object]],
    figures: List[Dict[str, str]],
    report_dir: Path,
) -> Path:
    reason_items = "".join("<li>%s</li>" % html.escape(reason) for reason in reasons)
    html_text = """<!doctype html>
<html lang="ja">
<head>
  <meta charset="utf-8">
  <title>{title}</title>
  <style>
    @page {{ size: A4; margin: 16mm 14mm; }}
    body {{ font-family: "Noto Sans CJK JP", "Hiragino Sans", "Yu Gothic", sans-serif; color: #1f2933; line-height: 1.55; }}
    h1 {{ font-size: 22px; margin-bottom: 4px; }}
    h2 {{ font-size: 16px; margin-top: 22px; border-bottom: 1px solid #d7dce2; padding-bottom: 4px; }}
    h3 {{ font-size: 13px; margin-top: 14px; }}
    .status {{ display: inline-block; padding: 5px 9px; background: #eef4ff; border: 1px solid #b8c7e6; border-radius: 4px; font-weight: bold; }}
    .summary-grid {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 8px; margin: 14px 0; }}
    .metric {{ border: 1px solid #d7dce2; padding: 8px; border-radius: 4px; }}
    .metric .label {{ font-size: 10px; color: #667085; }}
    .metric .value {{ font-size: 15px; font-weight: bold; }}
    .toc {{ border: 1px solid #d7dce2; background: #f8fafc; padding: 8px 12px; margin: 14px 0; }}
    .toc ol {{ margin: 4px 0 0 20px; padding: 0; }}
    .toc li {{ margin: 2px 0; }}
    .toc a {{ color: #1f2933; text-decoration: none; }}
    table {{ border-collapse: collapse; width: 100%; font-size: 9px; margin-top: 8px; }}
    th, td {{ border: 1px solid #d7dce2; padding: 4px 5px; vertical-align: top; }}
    th {{ background: #f3f5f7; }}
    figure {{ break-inside: avoid; margin: 14px 0; }}
    figure.pca-summary {{ display: block; width: 100%; }}
    figure.pca-plot {{ display: inline-block; width: 48%; margin: 8px 1%; vertical-align: top; }}
    figure.pca-plot figcaption {{ font-size: 8px; line-height: 1.35; }}
    figure.qc-plot {{ display: block; width: 100%; }}
    img {{ max-width: 100%; border: 1px solid #d7dce2; }}
    figcaption {{ font-size: 9px; color: #475467; }}
    .note {{ font-size: 10px; color: #475467; }}
  </style>
</head>
<body>
  <h1>{title}</h1>
  <p class="status">最終判定: {status}</p>
  <div class="toc">
    <strong>目次</strong>
    <ol>
      <li><a href="#conclusion">結論</a></li>
      <li><a href="#summary">主要指標</a></li>
      <li><a href="#sample-qc">サンプル品質評価</a></li>
      <li><a href="#qc-outliers">QC注意サンプル</a></li>
      <li><a href="#population-genetics">集団遺伝学的評価</a></li>
      <li><a href="#pca-removed">PCA除外サンプル</a></li>
      <li><a href="#pca-thresholds">PCA欠損率パラメータ提案</a></li>
      <li><a href="#analysis-figures">解析図</a></li>
    </ol>
  </div>
  <h2 id="conclusion">結論</h2>
  <p>{conclusion}</p>
  <ul>{reason_items}</ul>
  <p class="note">この報告書は解析結果評価のための自動要約です。PCAのみで強い集団史を主張せず、必要に応じてf-statistics、qpAdm、admixture graphで検証してください。</p>

  <h2 id="summary">主要指標</h2>
  <div class="summary-grid">
    <div class="metric"><div class="label">成功sample</div><div class="value">{done_count}/{sample_count}</div></div>
    <div class="metric"><div class="label">coverage中央値</div><div class="value">{median_coverage}X</div></div>
    <div class="metric"><div class="label">PCA採用サンプル</div><div class="value">{kept_samples}</div></div>
    <div class="metric"><div class="label">PCA採用site</div><div class="value">{kept_sites}</div></div>
  </div>

  <h2 id="sample-qc">サンプル品質評価</h2>
  <p class="note">PDF本文では主要列のみ表示します。damage指標、insert size、詳細QCメモを含む全列は supplements/sample_publication_qc.tsv を確認してください。</p>
  {sample_table}

  <h2 id="qc-outliers">QC注意サンプル</h2>
  <p class="note">低coverageまたはPCA欠損率が高いサンプルだけを抜き出しています。PCA上の外れ値と一致する場合は、低品質由来の分離に注意してください。</p>
  {qc_outlier_table}

  <h2 id="population-genetics">集団遺伝学的評価</h2>
  {pca_table}

  <h2 id="pca-removed">PCA除外サンプル</h2>
  <p class="note">PCA matrix QC filterで除外されたサンプルです。欠損率閾値やcallable site数を確認してください。</p>
  {removed_sample_table}

  <h2 id="pca-thresholds">PCA欠損率パラメータ提案</h2>
  <p class="note">現在の `--pca-max-sample-missing` と `--pca-max-site-missing` が妥当か、欠損率分布から候補値を提案します。最終判断ではcoverage、damage、解析目的も併せて確認してください。</p>
  {threshold_table}

  <h2 id="analysis-figures">解析図</h2>
  {figures}
</body>
</html>
""".format(
        title=html.escape(title),
        status=html.escape(STATUS_LABELS.get(status, status)),
        conclusion=html.escape(conclusion),
        reason_items=reason_items,
        done_count=int(sample_metrics.get("done_count") or 0),
        sample_count=int(sample_metrics.get("sample_count") or 0),
        median_coverage=html.escape(_format_number(sample_metrics.get("median_coverage"), 4)),
        kept_samples=int(pca_metrics.get("kept_samples") or 0),
        kept_sites=int(pca_metrics.get("kept_sites") or 0),
        sample_table=_html_table(
            sample_publication_rows,
            [
                "sample",
                "publication_quality",
                "mean_coverage",
                "mapping_rate",
                "duplication_rate",
                "pca_kept",
                "pca_missing_rate",
            ],
        ),
        pca_table=_html_table(pca_interpretation_rows, ["metric", "value", "interpretation"], limit=50),
        qc_outlier_table=_html_table(
            qc_outlier_rows,
            ["sample", "mean_coverage", "pca_missing_rate", "publication_quality", "reason"],
            limit=20,
        ),
        removed_sample_table=_html_table(
            removed_sample_rows,
            ["sample", "called_sites", "total_sites", "missing_rate", "reason"],
            limit=20,
        ),
        threshold_table=_html_table(
            threshold_rows,
            ["parameter", "current_value", "recommended_value", "action", "kept_at_recommended", "target_min_keep", "interpretation"],
            limit=20,
        ),
        figures=_figure_html(figures, report_dir),
    )
    path.write_text(html_text)
    return path


def _pca_interpretation_rows(sample_metrics: Dict[str, object], pca_metrics: Dict[str, object]) -> List[Dict[str, object]]:
    data_type = str(pca_metrics.get("data_type") or "")
    rows = [
        {
            "metric": "successful_samples",
            "value": int(sample_metrics.get("done_count") or 0),
            "interpretation": "品質評価に使えるサンプル数",
        },
        {
            "metric": "median_coverage",
            "value": _format_number(sample_metrics.get("median_coverage"), 4),
            "interpretation": "古DNAでは低カバレッジでもPCA可能だが、欠損率と併せて判断する",
        },
        {
            "metric": "pca_analysis_basis",
            "value": pca_metrics.get("analysis_variant", "standard"),
            "interpretation": "総合判定、採用サンプル数、採用site数、欠損率の算出に使用したPCA出力",
        },
        {
            "metric": "pca_kept_samples",
            "value": int(pca_metrics.get("kept_samples") or 0),
            "interpretation": "PCA行列QC後に残ったサンプル数",
        },
        {
            "metric": "pca_kept_sites",
            "value": int(pca_metrics.get("kept_sites") or 0),
            "interpretation": "PCA行列QC後に残ったsite数",
        },
        {
            "metric": "ld_pruned_sites",
            "value": int(pca_metrics.get("ld_pruned_sites") or 0),
            "interpretation": "EIGENSOFT/PCAに渡すLD pruning後site数",
        },
        {
            "metric": "median_pca_missingness",
            "value": _format_percent(float(pca_metrics["median_missing_rate"]) * 100.0, 2)
            if pca_metrics.get("median_missing_rate") is not None
            else "-",
            "interpretation": "サンプル欠損率が高い場合は低カバレッジ由来の分離に注意",
        },
    ]
    for pc in ("pc1", "pc2", "pc3", "pc4"):
        if pca_metrics.get(pc) is not None:
            rows.append(
                {
                    "metric": pc.upper() + "_explained",
                    "value": _format_percent(float(pca_metrics[pc]) * 100.0, 2),
                    "interpretation": "各主成分の説明分散",
                }
            )
    if data_type == "modern":
        rows.extend(
            [
                {
                    "metric": "modern_metadata_check",
                    "value": "not_run",
                    "interpretation": "現代馬ではbreed/population/地域/バッチなどのmetadataとPCA上の配置が一致するかを確認してください。",
                },
                {
                    "metric": "modern_outlier_check",
                    "value": "not_run",
                    "interpretation": "PCA上の外れ値が低coverage、重複率、バッチ、サンプル取り違え由来でないか確認してください。",
                },
                {
                    "metric": "batch_effect_check",
                    "value": "not_run",
                    "interpretation": "run、library、lane、解析バッチによる分離がないかmetadata色分けで確認してください。",
                },
                {
                    "metric": "f_statistics_qpadm",
                    "value": "not_run",
                    "interpretation": "PCAで見えた集団差を本文主張にする場合は、必要に応じてf3/f4 statisticsやqpAdmで検証してください。",
                },
            ]
        )
    else:
        rows.extend(
            [
                {
                    "metric": "contamination_estimation",
                    "value": "not_run",
                    "interpretation": "論文レベルの古DNA認証にはmtDNA contamination等の推定追加を推奨",
                },
                {
                    "metric": "sex_determination",
                    "value": "not_run",
                    "interpretation": "性染色体coverage比によるsex判定は未実装",
                },
                {
                    "metric": "mtdna_haplogroup",
                    "value": "not_run",
                    "interpretation": "mtDNA haplogroup/系統樹は未実装",
                },
                {
                    "metric": "f_statistics_qpadm",
                    "value": "not_run",
                    "interpretation": "集団史の強い主張にはf3/f4 statisticsやqpAdmの追加検証を推奨",
                },
            ]
        )
    return rows


def _threshold_text(threshold_rows: List[Dict[str, object]]) -> List[str]:
    lines = []
    for row in threshold_rows:
        parameter = row.get("parameter", "")
        current = row.get("current_value", "")
        recommended = row.get("recommended_value", "")
        interpretation = row.get("interpretation", "")
        lines.append(
            "%s: 現在値 %s、推奨候補 %s。%s"
            % (parameter, current or "-", recommended or "-", interpretation)
        )
    return lines


def generate_analysis_evaluation_report(config, title: Optional[str] = None, progress_enabled: bool = True) -> Dict[str, Path]:
    project = getattr(config, "project_accession", "project")
    title = title or "%s 解析結果評価レポート" % project
    results_dir = Path(config.results_dir)
    cohort_dir = results_dir / "cohort"
    report_dir = results_dir / "report"
    report_stem = _report_stem(project)
    paths = ReportPaths(
        report_dir=report_dir,
        figures_dir=report_dir / "figures",
        supplements_dir=report_dir / "supplements",
        html=report_dir / ("%s.html" % report_stem),
        pdf=report_dir / ("%s.pdf" % report_stem),
        summary=report_dir / "analysis_evaluation_summary.tsv",
        sample_qc=report_dir / "supplements" / "sample_publication_qc.tsv",
        pca_interpretation=report_dir / "supplements" / "pca_interpretation.tsv",
        pca_threshold_recommendations=report_dir / "supplements" / "pca_threshold_recommendations.tsv",
        pca_removed_samples=report_dir / "supplements" / "pca_removed_samples.tsv",
        qc_outliers=report_dir / "supplements" / "qc_outlier_samples.tsv",
        figure_captions=report_dir / "figure_captions.tsv",
        manuscript_text=report_dir / "analysis_evaluation_text_draft.md",
    )
    dashboard = AnalysisEvaluationReportDashboard(project, paths.report_dir, enabled=progress_enabled)
    try:
        dashboard.start_step(1, "依存関係確認")
        plt, HTML, supports_japanese = _require_report_dependencies()

        paths.report_dir.mkdir(parents=True, exist_ok=True)
        paths.supplements_dir.mkdir(parents=True, exist_ok=True)

        dashboard.start_step(2, "入力読み込み")
        sample_rows = _read_tsv(results_dir / "sample_qc_summary.tsv")
        primary_pca_dir, pca_metrics = _primary_pca_context(cohort_dir)
        missingness_rows = _read_tsv(primary_pca_dir / "pca_sample_missingness.tsv")
        dashboard.update_context(sample_count=len(sample_rows), pca_available=bool(pca_metrics.get("has_pca")))

        dashboard.start_step(3, "品質・PCA評価")
        sample_metrics = _sample_metrics(sample_rows)
        status, conclusion, reasons = _recommendation(sample_metrics, pca_metrics)
        sample_publication_rows = _build_sample_publication_rows(sample_rows, missingness_rows, results_dir)
        pca_interpretation_rows = _pca_interpretation_rows(sample_metrics, pca_metrics)
        pca_interpretation_rows.extend(_transversion_comparison(cohort_dir))
        threshold_rows = _pca_threshold_recommendations(primary_pca_dir, pca_metrics)
        removed_sample_rows = _pca_removed_sample_rows(primary_pca_dir)
        qc_outlier_rows = _qc_outlier_rows(sample_publication_rows)
        dashboard.update_context(sample_count=int(sample_metrics.get("done_count") or len(sample_rows)), recommendation=status)

        dashboard.start_step(4, "図作成")
        figures = _generate_report_figures(
            plt,
            sample_rows,
            missingness_rows,
            cohort_dir,
            paths.figures_dir,
            supports_japanese=supports_japanese,
        )
        dashboard.update_context(output=paths.figures_dir)

        dashboard.start_step(5, "補足表出力")
        summary_rows = [
            {"metric": "project", "value": project},
            {"metric": "recommendation", "value": status},
            {"metric": "conclusion", "value": conclusion},
            {"metric": "successful_samples", "value": sample_metrics.get("done_count", 0)},
            {"metric": "median_coverage", "value": _format_number(sample_metrics.get("median_coverage"), 4)},
            {"metric": "pca_analysis_basis", "value": pca_metrics.get("analysis_variant", "standard")},
            {"metric": "pca_kept_samples", "value": pca_metrics.get("kept_samples", 0)},
            {"metric": "pca_kept_sites", "value": pca_metrics.get("kept_sites", 0)},
            {"metric": "ld_pruned_sites", "value": pca_metrics.get("ld_pruned_sites", 0)},
        ]
        _write_tsv(paths.summary, summary_rows, ["metric", "value"])
        _write_tsv(paths.sample_qc, sample_publication_rows)
        _write_tsv(paths.pca_interpretation, pca_interpretation_rows, ["metric", "value", "interpretation"])
        _write_tsv(paths.pca_removed_samples, removed_sample_rows, ["sample", "called_sites", "total_sites", "missing_rate", "reason"])
        _write_tsv(
            paths.qc_outliers,
            qc_outlier_rows,
            ["sample", "mean_coverage", "pca_missing_rate", "publication_quality", "reason"],
        )
        _write_tsv(
            paths.pca_threshold_recommendations,
            threshold_rows,
            [
                "parameter",
                "current_value",
                "recommended_value",
                "action",
                "kept_at_recommended",
                "target_min_keep",
                "basis",
                "interpretation",
            ],
        )
        _write_tsv(paths.figure_captions, figures, ["figure", "file", "caption"])
        dashboard.update_context(output=paths.supplements_dir)

        dashboard.start_step(6, "本文・HTML作成")
        _write_manuscript_text(
            paths.manuscript_text,
            title,
            status,
            conclusion,
            reasons + _threshold_text(threshold_rows),
            sample_metrics,
            pca_metrics,
        )
        _write_html_report(
            paths.html,
            title,
            status,
            conclusion,
            reasons,
            sample_metrics,
            pca_metrics,
            sample_publication_rows,
            pca_interpretation_rows,
            threshold_rows,
            removed_sample_rows,
            qc_outlier_rows,
            figures,
            paths.report_dir,
        )
        dashboard.update_context(output=paths.html)

        dashboard.start_step(7, "PDF変換")
        HTML(filename=str(paths.html), base_url=str(paths.report_dir)).write_pdf(str(paths.pdf))
        dashboard.update_context(output=paths.pdf)
        dashboard.finish(status)
        logger.info("analysis evaluation report を出力しました: %s", paths.pdf)
        return {
            "pdf": paths.pdf,
            "html": paths.html,
            "summary": paths.summary,
            "sample_qc": paths.sample_qc,
            "pca_interpretation": paths.pca_interpretation,
            "pca_threshold_recommendations": paths.pca_threshold_recommendations,
            "pca_removed_samples": paths.pca_removed_samples,
            "qc_outliers": paths.qc_outliers,
            "figure_captions": paths.figure_captions,
            "manuscript_text": paths.manuscript_text,
        }
    except Exception:
        dashboard.fail()
        raise
    finally:
        dashboard.close()


# Backward-compatible aliases for older callers/tests/imports.
PublicationReportDashboard = AnalysisEvaluationReportDashboard
generate_publication_report = generate_analysis_evaluation_report
