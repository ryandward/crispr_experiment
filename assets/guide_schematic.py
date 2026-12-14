"""The drawing on the overview page: one guide, in context and in a series.

The left panel places a real guide from the bundled Zymomonas assembly on its
gene, which is what the Design guides page produces. The right panel scores
single-base variants of that same guide with `mismatch.py`'s own weights, which
is what the Tune activity page produces. Nothing here is illustrative filler:
the variants and their predicted activities are computed when the widget is
built, by the same function the command line tools call.
"""

import os

from PyQt5.QtCore import QRectF, Qt
from PyQt5.QtGui import QBrush, QColor, QFont, QFontMetricsF, QPainter, QPainterPath, QPen
from PyQt5.QtWidgets import QSizePolicy, QWidget

try:
    from assets import theme
except ImportError:
    import theme

ASSETS_DIR = os.path.dirname(os.path.abspath(__file__))

# A guide the suite designed from sequences/GCA_003054575.1.gb: the hisC1
# aminotransferase of Zymomonas mobilis ZM4, one site in the genome.
EXAMPLE = {
    "gene": "hisC1",
    "locus_tag": "ZMO1_ZMO0002",
    "chr": "CP023715.1",
    "spacer": "GCCATCGCCTTTGGTGAAGC",
    "pam": "AGG",
    "tar_start": 2692,
    "tar_end": 2712,
    "offset": 155,
    "gene_length": 1086,
}


def _load_variants(spacer, count=5):
    """Score single-base variants of `spacer` across the predicted range.

    Returns (variant, position, base, activity) with activity on 0 to 1, where
    1 is the perfect match. Falls back to an empty list when the weights file
    is missing, so the drawing still renders.
    """
    try:
        import sys

        if ASSETS_DIR not in sys.path:
            sys.path.insert(0, ASSETS_DIR)
        from mismatch import calculate_y_pred, read_parameters

        params = read_parameters(os.path.join(ASSETS_DIR, "mismatch_parameters.csv"))
    except Exception:
        return []

    scored = []
    for position in range(len(spacer)):
        for base in "ACGT":
            if base == spacer[position]:
                continue
            variant = spacer[:position] + base + spacer[position + 1 :]
            try:
                y = calculate_y_pred(spacer, variant, params["GC_content"], params)
            except Exception:
                y = None
            if y is not None:
                scored.append((variant, position, base, y))

    if not scored:
        return []

    # Pick the variants nearest to an even spread of predicted activities, which
    # is the selection the Tune activity page makes.
    chosen = []
    pool = list(scored)
    for step in range(count):
        wanted = step / float(count - 1) if count > 1 else 1.0
        nearest = min(pool, key=lambda item: abs(item[3] - wanted))
        pool.remove(nearest)
        chosen.append(nearest)
    chosen.sort(key=lambda item: item[3], reverse=True)
    return chosen


class GuideSchematic(QWidget):
    """Two panels: the guide on its gene, and the knockdown series built from it."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumHeight(224)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.variants = _load_variants(EXAMPLE["spacer"])

        self.label_font = theme.ui_font(8)
        self.caption_font = theme.ui_font(9)
        self.heading_font = theme.ui_font(9, QFont.DemiBold)
        self.seq_font = theme.mono_font(9)
        self.seq_metrics = QFontMetricsF(self.seq_font)

    def sizeHint(self):
        from PyQt5.QtCore import QSize

        return QSize(900, 232)

    # ------------------------------------------------------------------ paint

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.setRenderHints(QPainter.Antialiasing | QPainter.TextAntialiasing)
        painter.fillRect(self.rect(), QColor(theme.PAPER))

        split = int(self.width() * 0.54)
        self.draw_context(painter, QRectF(0, 0, split - 18, self.height()))
        self.draw_series(painter, QRectF(split, 0, self.width() - split, self.height()))
        painter.end()

    def _heading(self, painter, rect, text, note):
        painter.setFont(self.heading_font)
        painter.setPen(QColor(theme.TEXT))
        painter.drawText(QRectF(rect.x(), rect.y(), rect.width(), 16),
                         Qt.AlignLeft | Qt.AlignVCenter, text)
        painter.setFont(self.label_font)
        painter.setPen(QColor(theme.TEXT_MUTED))
        painter.drawText(QRectF(rect.x(), rect.y() + 17, rect.width(), 14),
                         Qt.AlignLeft | Qt.AlignVCenter, note)

    def draw_context(self, painter, rect):
        """The gene, the guide's place on it, and the protospacer up close."""
        self._heading(
            painter,
            rect,
            "One guide on its gene",
            f"{EXAMPLE['gene']}, locus {EXAMPLE['locus_tag']}, "
            f"on {EXAMPLE['chr']}",
        )

        left = rect.x()
        width = rect.width()

        # --- the gene, drawn as an arrow that points the way it is read -----
        gene_top = rect.y() + 52
        gene_height = 26.0
        arrow_width = 14.0
        path = QPainterPath()
        path.moveTo(left, gene_top)
        path.lineTo(left + width - arrow_width, gene_top)
        path.lineTo(left + width, gene_top + gene_height / 2)
        path.lineTo(left + width - arrow_width, gene_top + gene_height)
        path.lineTo(left, gene_top + gene_height)
        path.closeSubpath()
        painter.fillPath(path, QBrush(QColor("#E8EDF4")))
        painter.setPen(QPen(QColor(theme.HAIRLINE_STRONG), 1))
        painter.drawPath(path)

        painter.setFont(self.label_font)
        painter.setPen(QColor(theme.TEXT_MUTED))
        painter.drawText(
            QRectF(left + 8, gene_top, width - 30, gene_height),
            Qt.AlignLeft | Qt.AlignVCenter,
            f"{EXAMPLE['gene_length']:,} bp",
        )

        # --- the guide's position inside the gene ---------------------------
        fraction = EXAMPLE["offset"] / float(EXAMPLE["gene_length"])
        guide_x = left + fraction * (width - arrow_width)
        guide_width = max(6.0, (20.0 / EXAMPLE["gene_length"]) * (width - arrow_width))
        painter.fillRect(
            QRectF(guide_x, gene_top - 4, guide_width, gene_height + 8),
            QColor(theme.ACCENT),
        )

        painter.setFont(self.label_font)
        painter.setPen(QColor(theme.ACCENT))
        painter.drawText(
            QRectF(guide_x + guide_width + 6, gene_top - 18, 200, 14),
            Qt.AlignLeft | Qt.AlignVCenter,
            f"{EXAMPLE['offset']} bp into the gene",
        )

        # --- the protospacer and its PAM, base by base ----------------------
        seq_top = gene_top + gene_height + 40
        spacer = EXAMPLE["spacer"]
        pam = EXAMPLE["pam"]
        advance = self.seq_metrics.horizontalAdvance("G")
        total = advance * (len(spacer) + len(pam))
        # The protospacer is the subject of this panel, so let it grow to fill
        # the width rather than sitting small against the left edge.
        scale = ((width - 16) / total) if total else 1.0

        font = theme.mono_font(max(8, min(15, int(9 * scale))))
        metrics = QFontMetricsF(font)
        advance = metrics.horizontalAdvance("G")
        painter.setFont(font)

        # Two leaders from the guide's block on the gene down to the sequence,
        # so the zoom is read as a zoom rather than two unrelated rows.
        spacer_width = advance * len(spacer)
        painter.setPen(QPen(QColor(theme.HAIRLINE_STRONG), 1, Qt.DashLine))
        painter.drawLine(
            int(guide_x), int(gene_top + gene_height + 5),
            int(left), int(seq_top - 5),
        )
        painter.drawLine(
            int(guide_x + guide_width), int(gene_top + gene_height + 5),
            int(left + spacer_width), int(seq_top - 5),
        )

        x = left
        baseline = seq_top + metrics.ascent() + 4
        for base in spacer:
            painter.setPen(QColor(theme.BASE_COLORS.get(base, theme.TEXT)))
            painter.drawText(QRectF(x, seq_top, advance + 2, metrics.height() + 8),
                             Qt.AlignLeft | Qt.AlignVCenter, base)
            x += advance

        pam_rect = QRectF(x - 2, seq_top - 1, advance * len(pam) + 6,
                          metrics.height() + 10)
        painter.fillRect(pam_rect, QColor("#F2E6CC"))
        for base in pam:
            painter.setPen(QColor("#8A5A0C"))
            painter.drawText(QRectF(x, seq_top, advance + 2, metrics.height() + 8),
                             Qt.AlignLeft | Qt.AlignVCenter, base)
            x += advance

        painter.setFont(self.label_font)
        painter.setPen(QColor(theme.TEXT_MUTED))
        painter.drawText(
            QRectF(left, seq_top + metrics.height() + 12, width, 14),
            Qt.AlignLeft | Qt.AlignVCenter,
            "20 nt spacer",
        )
        painter.setPen(QColor("#8A5A0C"))
        painter.drawText(
            QRectF(pam_rect.x(), seq_top + metrics.height() + 12, 120, 14),
            Qt.AlignLeft | Qt.AlignVCenter,
            "PAM",
        )

        # --- the coordinate line, spanning the target and nothing else -------
        rule_y = seq_top + metrics.height() + 34
        painter.setPen(QPen(QColor(theme.HAIRLINE_STRONG), 1))
        painter.drawLine(int(left), int(rule_y), int(left + spacer_width), int(rule_y))
        painter.drawLine(int(left), int(rule_y - 3), int(left), int(rule_y + 3))
        painter.drawLine(
            int(left + spacer_width), int(rule_y - 3),
            int(left + spacer_width), int(rule_y + 3),
        )
        painter.setFont(self.label_font)
        painter.setPen(QColor(theme.TEXT_MUTED))
        painter.drawText(
            QRectF(left, rule_y + 5, spacer_width, 14),
            Qt.AlignLeft | Qt.AlignVCenter,
            f"{EXAMPLE['tar_start']:,}",
        )
        painter.drawText(
            QRectF(left, rule_y + 5, spacer_width, 14),
            Qt.AlignRight | Qt.AlignVCenter,
            f"{EXAMPLE['tar_end']:,}",
        )

    def draw_series(self, painter, rect):
        """The same guide, weakened one base at a time."""
        self._heading(
            painter,
            rect,
            "The same guide, as a knockdown series",
            "predicted activity from the bundled weights",
        )

        if not self.variants:
            painter.setFont(self.caption_font)
            painter.setPen(QColor(theme.TEXT_MUTED))
            painter.drawText(rect, Qt.AlignCenter,
                             "Activity weights not found in assets/")
            return

        rows = [(EXAMPLE["spacer"], None, None, 1.0)] + self.variants
        top = rect.y() + 52
        row_height = min(26.0, (rect.height() - 70) / len(rows))

        seq_font = theme.mono_font(8)
        seq_metrics = QFontMetricsF(seq_font)
        advance = seq_metrics.horizontalAdvance("G")
        seq_width = advance * len(EXAMPLE["spacer"])
        bar_x = rect.x() + seq_width + 58
        bar_width = max(40.0, rect.right() - bar_x - 42)

        for index, (sequence, position, base, activity) in enumerate(rows):
            y = top + index * row_height
            clamped = max(0.0, min(1.0, activity))

            painter.setFont(seq_font)
            x = rect.x()
            for offset, letter in enumerate(sequence):
                if offset == position:
                    painter.fillRect(
                        QRectF(x - 1, y + 1, advance + 2, row_height - 4),
                        QColor("#F7E9CE"),
                    )
                painter.setPen(QColor(theme.BASE_COLORS.get(letter, theme.TEXT)))
                painter.drawText(QRectF(x, y, advance + 2, row_height),
                                 Qt.AlignLeft | Qt.AlignVCenter, letter)
                x += advance

            painter.setFont(self.label_font)
            if position is None:
                painter.setPen(QColor(theme.TEXT_MUTED))
                painter.drawText(QRectF(x + 8, y, 46, row_height),
                                 Qt.AlignLeft | Qt.AlignVCenter, "match")
            else:
                painter.setPen(QColor(theme.ACCENT))
                painter.drawText(
                    QRectF(x + 8, y, 46, row_height),
                    Qt.AlignLeft | Qt.AlignVCenter,
                    f"{EXAMPLE['spacer'][position]}{position + 1}{base}",
                )

            track = QRectF(bar_x, y + row_height / 2 - 4, bar_width, 8)
            painter.fillRect(track, QColor(theme.WELL))
            fill = QRectF(bar_x, track.y(), bar_width * clamped, track.height())
            painter.fillRect(
                fill, QColor(theme.PRIMARY if position is None else theme.ACCENT)
            )

            painter.setFont(self.label_font)
            painter.setPen(QColor(theme.TEXT_MUTED))
            painter.drawText(
                QRectF(bar_x + bar_width + 6, y, 40, row_height),
                Qt.AlignLeft | Qt.AlignVCenter,
                f"{clamped:.2f}",
            )

        painter.setFont(self.label_font)
        painter.setPen(QColor(theme.TEXT_MUTED))
        painter.drawText(
            QRectF(rect.x(), top + len(rows) * row_height + 8, rect.width(), 16),
            Qt.AlignLeft | Qt.AlignVCenter,
            "A mismatch far from the PAM costs almost nothing. One beside it "
            "costs most.",
        )
