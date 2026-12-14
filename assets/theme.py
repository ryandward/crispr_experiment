"""Shared visual language for the Barcoder suite.

Every widget in the suite draws its colour, type and spacing from this module so
that the four tools read as one instrument rather than four dialogs. The palette
keeps the application chrome deliberately quiet and spends its saturation on the
only thing a guide designer actually reads closely, which is sequence: spacers,
PAMs and the single substituted base in a mismatch variant are painted by
`SequenceDelegate` in the four base colours used by alignment viewers.

Nothing here imports from the rest of the suite, so a page can be run on its own
for development and still look correct.
"""

import os

from PyQt5.QtCore import QRectF, QSize, Qt
from PyQt5.QtGui import QColor, QFont, QFontDatabase, QFontMetricsF, QPainter, QPalette
from PyQt5.QtWidgets import (
    QApplication,
    QFrame,
    QGraphicsDropShadowEffect,
    QHBoxLayout,
    QLabel,
    QSizePolicy,
    QStyle,
    QStyledItemDelegate,
    QStyleOptionViewItem,
    QVBoxLayout,
    QWidget,
)

# --------------------------------------------------------------------------
# Tokens
# --------------------------------------------------------------------------

INK = "#0E1621"  # navigation rail, window chrome
INK_RAISED = "#182333"  # hovered or selected rail items
INK_LINE = "#253243"  # hairlines drawn on the rail
INK_TEXT = "#E7EDF5"
INK_TEXT_MUTED = "#8494A8"

CANVAS = "#ECEFF3"  # the surface the cards sit on
PAPER = "#FFFFFF"  # cards, tables, inputs
WELL = "#F4F6F9"  # recessed areas: read-only fields, table headers
HAIRLINE = "#DBE0E7"
HAIRLINE_STRONG = "#C3CAD4"

TEXT = "#121A24"
TEXT_MUTED = "#5D6B7C"
TEXT_FAINT = "#8894A3"
TEXT_DISABLED = "#A7B1BD"

PRIMARY = "#1B2B45"  # primary action fill
PRIMARY_HOVER = "#25395A"
PRIMARY_PRESSED = "#141F33"
ACCENT = "#C07C14"  # the one warm note: active rail marker, focus, counts
ACCENT_SOFT = "#FBF2E2"
POSITIVE = "#1F7A4D"
POSITIVE_SOFT = "#E8F3ED"
CAUTION = "#A8442F"
CAUTION_SOFT = "#FAEBE7"

# Alignment-viewer base colours, desaturated enough to read as text at 9pt.
BASE_COLORS = {
    "A": "#2F8558",
    "C": "#2C62B4",
    "G": "#A5741A",
    "T": "#B14A40",
    "N": "#8894A3",
}

RADIUS = 6
RADIUS_LARGE = 10

# Font stacks, resolved against what the machine actually has installed.
_UI_STACK = [
    "Inter",
    "Adwaita Sans",
    "Segoe UI",
    "Source Sans 3",
    "Noto Sans",
    "DejaVu Sans",
]
_MONO_STACK = [
    "Source Code Pro",
    "JetBrains Mono",
    "IBM Plex Mono",
    "Roboto Mono",
    "DejaVu Sans Mono",
    "Monospace",
]

_ICON_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "icons")


def _icon(name):
    """An absolute path for QSS url(), which does not resolve relative paths."""
    return os.path.join(_ICON_DIR, name).replace("\\", "/")


_resolved = {}


def _resolve(stack, fallback):
    """Return the first family in `stack` that this machine can render."""
    key = tuple(stack)
    if key not in _resolved:
        available = set(QFontDatabase().families())
        _resolved[key] = next((f for f in stack if f in available), fallback)
    return _resolved[key]


def ui_family():
    return _resolve(_UI_STACK, "Sans Serif")


def mono_family():
    return _resolve(_MONO_STACK, "Monospace")


def ui_font(size=10, weight=QFont.Normal, letter_spacing=0.0):
    font = QFont(ui_family(), size, weight)
    font.setStyleStrategy(QFont.PreferAntialias)
    if letter_spacing:
        font.setLetterSpacing(QFont.PercentageSpacing, 100 + letter_spacing)
    return font


def mono_font(size=10, weight=QFont.Normal):
    font = QFont(mono_family(), size, weight)
    font.setStyleStrategy(QFont.PreferAntialias)
    font.setFixedPitch(True)
    return font


# --------------------------------------------------------------------------
# Application-wide palette and stylesheet
# --------------------------------------------------------------------------


def palette():
    """A light palette, so the suite looks the same under any desktop theme."""
    p = QPalette()
    p.setColor(QPalette.Window, QColor(CANVAS))
    p.setColor(QPalette.WindowText, QColor(TEXT))
    p.setColor(QPalette.Base, QColor(PAPER))
    p.setColor(QPalette.AlternateBase, QColor(WELL))
    p.setColor(QPalette.ToolTipBase, QColor(INK))
    p.setColor(QPalette.ToolTipText, QColor(INK_TEXT))
    p.setColor(QPalette.Text, QColor(TEXT))
    p.setColor(QPalette.Button, QColor(PAPER))
    p.setColor(QPalette.ButtonText, QColor(TEXT))
    p.setColor(QPalette.BrightText, QColor(CAUTION))
    p.setColor(QPalette.Link, QColor(PRIMARY))
    p.setColor(QPalette.Highlight, QColor(PRIMARY))
    p.setColor(QPalette.HighlightedText, QColor("#FFFFFF"))
    p.setColor(QPalette.Disabled, QPalette.Text, QColor(TEXT_DISABLED))
    p.setColor(QPalette.Disabled, QPalette.ButtonText, QColor(TEXT_DISABLED))
    p.setColor(QPalette.Disabled, QPalette.WindowText, QColor(TEXT_DISABLED))
    return p


def stylesheet():
    """The suite's QSS, built from the tokens above."""
    return f"""
    QWidget {{
        background-color: {CANVAS};
        color: {TEXT};
        font-family: "{ui_family()}";
        font-size: 10pt;
    }}

    QToolTip {{
        background-color: {INK};
        color: {INK_TEXT};
        border: none;
        padding: 6px 9px;
        font-size: 9pt;
    }}

    /* ---- the navigation rail -------------------------------------- */
    #NavRail {{
        background-color: {INK};
        border: none;
    }}
    #NavRail QLabel {{
        background: transparent;
        color: {INK_TEXT_MUTED};
    }}
    #NavWordmark {{
        color: {INK_TEXT};
        font-size: 15pt;
        font-weight: 600;
    }}
    #NavTagline {{
        color: {INK_TEXT_MUTED};
        font-size: 9pt;
    }}
    #NavGroup {{
        color: #6E7F94;
        font-size: 9pt;
        font-weight: 600;
        padding: 0px 18px;
    }}
    #NavRail QPushButton {{
        background-color: transparent;
        color: {INK_TEXT_MUTED};
        border: none;
        border-left: 3px solid transparent;
        padding: 10px 16px 10px 15px;
        text-align: left;
        font-size: 10pt;
    }}
    #NavRail QPushButton:hover {{
        background-color: {INK_RAISED};
        color: {INK_TEXT};
    }}
    #NavRail QPushButton:checked {{
        background-color: {INK_RAISED};
        color: {INK_TEXT};
        border-left: 3px solid {ACCENT};
        font-weight: 600;
    }}
    #NavFootnote {{
        color: #5E6E82;
        font-size: 8pt;
    }}

    /* ---- page header ----------------------------------------------- */
    #PageHeader {{
        background-color: {PAPER};
        border-bottom: 1px solid {HAIRLINE};
    }}
    #PageTitle {{
        font-size: 17pt;
        font-weight: 600;
        color: {TEXT};
        background: transparent;
    }}
    #PagePurpose {{
        font-size: 10pt;
        color: {TEXT_MUTED};
        background: transparent;
    }}

    /* ---- cards ------------------------------------------------------ */
    #Card {{
        background-color: {PAPER};
        border: 1px solid {HAIRLINE};
        border-radius: {RADIUS_LARGE}px;
    }}
    #Card:disabled {{
        background-color: {WELL};
    }}
    #CardTitle {{
        font-size: 11pt;
        font-weight: 600;
        color: {TEXT};
        background: transparent;
    }}
    #CardNote {{
        font-size: 9pt;
        color: {TEXT_MUTED};
        background: transparent;
    }}
    /* The id has to be qualified: a bare #CardStep loses to the
       `#Card QLabel` rule below, which would blank the chip's fill. */
    #Card QLabel#CardStep {{
        background-color: {PRIMARY};
        color: #FFFFFF;
        border-radius: 11px;
        font-size: 9pt;
        font-weight: 600;
        min-width: 22px;
        max-width: 22px;
        min-height: 22px;
        max-height: 22px;
    }}
    #Card QLabel, #Card QCheckBox {{
        background: transparent;
    }}
    #FieldLabel {{
        color: {TEXT_MUTED};
        font-size: 9pt;
        background: transparent;
    }}
    #Divider {{
        background-color: {HAIRLINE};
        max-height: 1px;
        min-height: 1px;
        border: none;
    }}

    /* ---- inputs ------------------------------------------------------ */
    QLineEdit, QComboBox, QSpinBox, QTextEdit, QPlainTextEdit, QAbstractSpinBox {{
        background-color: {PAPER};
        color: {TEXT};
        border: 1px solid {HAIRLINE_STRONG};
        border-radius: {RADIUS}px;
        padding: 6px 9px;
        selection-background-color: {PRIMARY};
        selection-color: #FFFFFF;
    }}
    QLineEdit:focus, QComboBox:focus, QSpinBox:focus,
    QTextEdit:focus, QPlainTextEdit:focus {{
        border: 1px solid {ACCENT};
    }}
    QLineEdit:disabled, QComboBox:disabled, QSpinBox:disabled,
    QTextEdit:disabled, QPlainTextEdit:disabled {{
        background-color: {WELL};
        color: {TEXT_DISABLED};
        border: 1px solid {HAIRLINE};
    }}
    QLineEdit[mono="true"], QTextEdit[mono="true"] {{
        font-family: "{mono_family()}";
        font-size: 10pt;
    }}
    QComboBox::drop-down {{
        border: none;
        width: 22px;
    }}
    QComboBox::down-arrow {{
        image: none;
        border-left: 4px solid transparent;
        border-right: 4px solid transparent;
        border-top: 5px solid {TEXT_MUTED};
        width: 0px;
        height: 0px;
        margin-right: 8px;
    }}
    QComboBox QAbstractItemView {{
        background-color: {PAPER};
        color: {TEXT};
        border: 1px solid {HAIRLINE_STRONG};
        selection-background-color: {WELL};
        selection-color: {TEXT};
        outline: none;
        padding: 4px;
    }}
    QAbstractSpinBox::up-button, QAbstractSpinBox::down-button {{
        background-color: {WELL};
        border-left: 1px solid {HAIRLINE};
        width: 16px;
    }}
    QAbstractSpinBox::up-arrow {{
        border-left: 3px solid transparent;
        border-right: 3px solid transparent;
        border-bottom: 4px solid {TEXT_MUTED};
        width: 0px;
        height: 0px;
    }}
    QAbstractSpinBox::down-arrow {{
        border-left: 3px solid transparent;
        border-right: 3px solid transparent;
        border-top: 4px solid {TEXT_MUTED};
        width: 0px;
        height: 0px;
    }}

    QCheckBox {{
        spacing: 8px;
        color: {TEXT};
    }}
    QCheckBox::indicator {{
        width: 15px;
        height: 15px;
        border: 1px solid {HAIRLINE_STRONG};
        border-radius: 3px;
        background-color: {PAPER};
    }}
    QCheckBox::indicator:checked {{
        background-color: {PRIMARY};
        border: 1px solid {PRIMARY};
        image: url("{_icon('check.png')}");
    }}
    QCheckBox::indicator:checked:disabled {{
        background-color: {HAIRLINE};
        border: 1px solid {HAIRLINE};
        image: url("{_icon('check-dim.png')}");
    }}
    QCheckBox::indicator:disabled {{
        background-color: {WELL};
        border: 1px solid {HAIRLINE};
    }}
    QCheckBox:disabled {{
        color: {TEXT_DISABLED};
    }}

    /* ---- buttons ------------------------------------------------------ */
    QPushButton {{
        background-color: {PAPER};
        color: {TEXT};
        border: 1px solid {HAIRLINE_STRONG};
        border-radius: {RADIUS}px;
        padding: 7px 14px;
    }}
    QPushButton:hover {{
        background-color: {WELL};
        border-color: {TEXT_FAINT};
    }}
    QPushButton:pressed {{
        background-color: {HAIRLINE};
    }}
    QPushButton:disabled {{
        background-color: {WELL};
        color: {TEXT_DISABLED};
        border-color: {HAIRLINE};
    }}
    QPushButton[variant="primary"] {{
        background-color: {PRIMARY};
        color: #FFFFFF;
        border: 1px solid {PRIMARY};
        font-weight: 600;
        padding: 9px 20px;
    }}
    QPushButton[variant="primary"]:hover {{
        background-color: {PRIMARY_HOVER};
        border-color: {PRIMARY_HOVER};
    }}
    QPushButton[variant="primary"]:pressed {{
        background-color: {PRIMARY_PRESSED};
    }}
    QPushButton[variant="primary"]:disabled {{
        background-color: {HAIRLINE};
        color: {TEXT_DISABLED};
        border-color: {HAIRLINE};
    }}
    QPushButton[variant="accent"] {{
        background-color: {ACCENT};
        color: #FFFFFF;
        border: 1px solid {ACCENT};
        font-weight: 600;
        padding: 9px 20px;
    }}
    QPushButton[variant="accent"]:hover {{
        background-color: #A96B0D;
        border-color: #A96B0D;
    }}
    QPushButton[variant="accent"]:disabled {{
        background-color: {HAIRLINE};
        color: {TEXT_DISABLED};
        border-color: {HAIRLINE};
    }}
    QPushButton[variant="quiet"] {{
        background-color: transparent;
        border: 1px solid transparent;
        color: {TEXT_MUTED};
        padding: 6px 10px;
    }}
    QPushButton[variant="quiet"]:hover {{
        background-color: {WELL};
        color: {TEXT};
    }}

    /* ---- tables -------------------------------------------------------- */
    QTableWidget, QTableView {{
        background-color: {PAPER};
        alternate-background-color: {PAPER};
        border: none;
        gridline-color: transparent;
        font-family: "{mono_family()}";
        font-size: 9pt;
        selection-background-color: {ACCENT_SOFT};
        selection-color: {TEXT};
        outline: none;
    }}
    QTableWidget::item, QTableView::item {{
        padding: 0px 10px;
        border: none;
        border-bottom: 1px solid #F0F2F5;
    }}
    QHeaderView {{
        background-color: {WELL};
    }}
    QHeaderView::section:horizontal {{
        background-color: {WELL};
        color: {TEXT_MUTED};
        font-family: "{ui_family()}";
        font-size: 9pt;
        font-weight: 600;
        padding: 7px 10px;
        border: none;
        border-bottom: 1px solid {HAIRLINE_STRONG};
        border-right: 1px solid {HAIRLINE};
    }}
    QHeaderView::section:vertical {{
        background-color: {WELL};
        color: {TEXT_FAINT};
        font-family: "{mono_family()}";
        font-size: 8pt;
        border: none;
        border-right: 1px solid {HAIRLINE};
        padding-right: 6px;
    }}
    QTableCornerButton::section {{
        background-color: {WELL};
        border: none;
        border-bottom: 1px solid {HAIRLINE_STRONG};
    }}

    /* ---- scrollbars ---------------------------------------------------- */
    QScrollArea {{
        background-color: {CANVAS};
        border: none;
    }}
    QScrollBar:vertical {{
        background: transparent;
        width: 11px;
        margin: 0px;
    }}
    QScrollBar::handle:vertical {{
        background: {HAIRLINE_STRONG};
        border-radius: 5px;
        min-height: 36px;
    }}
    QScrollBar::handle:vertical:hover {{ background: {TEXT_FAINT}; }}
    QScrollBar:horizontal {{
        background: transparent;
        height: 11px;
        margin: 0px;
    }}
    QScrollBar::handle:horizontal {{
        background: {HAIRLINE_STRONG};
        border-radius: 5px;
        min-width: 36px;
    }}
    QScrollBar::handle:horizontal:hover {{ background: {TEXT_FAINT}; }}
    QScrollBar::add-line, QScrollBar::sub-line {{ height: 0px; width: 0px; }}
    QScrollBar::add-page, QScrollBar::sub-page {{ background: transparent; }}

    /* ---- dialogs ------------------------------------------------------- */
    QMessageBox, QProgressDialog, QFileDialog {{
        background-color: {PAPER};
    }}
    QMessageBox QLabel, QProgressDialog QLabel {{
        background: transparent;
        color: {TEXT};
    }}
    QProgressBar {{
        background-color: {WELL};
        border: none;
        border-radius: 3px;
        height: 6px;
        text-align: center;
        color: transparent;
    }}
    QProgressBar::chunk {{
        background-color: {ACCENT};
        border-radius: 3px;
    }}
    """


def apply_theme(app):
    """Point an application at the suite's palette, font and stylesheet."""
    app.setStyle("Fusion")
    app.setPalette(palette())
    app.setFont(ui_font(10))
    app.setStyleSheet(stylesheet())


# --------------------------------------------------------------------------
# Building blocks
# --------------------------------------------------------------------------


def shadow(widget, blur=18, dy=2, alpha=26):
    """Lift a card off the canvas. QSS has no box-shadow, so this is an effect."""
    effect = QGraphicsDropShadowEffect(widget)
    effect.setBlurRadius(blur)
    effect.setXOffset(0)
    effect.setYOffset(dy)
    effect.setColor(QColor(16, 26, 40, alpha))
    widget.setGraphicsEffect(effect)
    return widget


class Card(QFrame):
    """A titled panel. `step` numbers it when the panel really is a stage of a
    sequence, which in this suite means a stage the previous one has to unlock."""

    def __init__(self, title="", note="", step=None, parent=None):
        super().__init__(parent)
        self.setObjectName("Card")
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Maximum)

        outer = QVBoxLayout(self)
        outer.setContentsMargins(20, 16, 20, 18)
        outer.setSpacing(14)

        self.header = QHBoxLayout()
        self.header.setSpacing(10)
        if step is not None:
            chip = QLabel(str(step))
            chip.setObjectName("CardStep")
            chip.setAlignment(Qt.AlignCenter)
            self.header.addWidget(chip, 0, Qt.AlignTop)

        titles = QVBoxLayout()
        titles.setSpacing(2)
        self.title_label = QLabel(title)
        self.title_label.setObjectName("CardTitle")
        titles.addWidget(self.title_label)
        self.note_label = QLabel(note)
        self.note_label.setObjectName("CardNote")
        self.note_label.setWordWrap(True)
        self.note_label.setVisible(bool(note))
        titles.addWidget(self.note_label)
        self.header.addLayout(titles, 1)

        outer.addLayout(self.header)

        self.body = QVBoxLayout()
        self.body.setSpacing(12)
        outer.addLayout(self.body)

        shadow(self)

    def set_note(self, text):
        self.note_label.setText(text)
        self.note_label.setVisible(bool(text))

    def add(self, item, stretch=0):
        if isinstance(item, QWidget):
            self.body.addWidget(item, stretch)
        else:
            self.body.addLayout(item, stretch)
        return item

    def add_header_widget(self, widget):
        self.header.addWidget(widget, 0, Qt.AlignVCenter)
        return widget


def field_label(text):
    label = QLabel(text)
    label.setObjectName("FieldLabel")
    return label


def divider():
    line = QFrame()
    line.setObjectName("Divider")
    line.setFrameShape(QFrame.HLine)
    return line


class Readout(QWidget):
    """A number the program reports back, set as type rather than as a control.

    Counts used to be rendered as filled pills, which put them in the same
    visual class as the buttons beside them and invited a click that does
    nothing. A readout is a figure and a caption: no fill, no border, no
    rounded box, nothing that reads as pressable.
    """

    TONES = {
        "neutral": TEXT,
        "accent": ACCENT,
        "positive": POSITIVE,
        "caution": CAUTION,
    }

    def __init__(self, value="", label="", tone="neutral", parent=None):
        super().__init__(parent)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)

        self.value_label = QLabel(value)
        self.value_label.setFont(mono_font(11, QFont.DemiBold))
        layout.addWidget(self.value_label, 0, Qt.AlignBaseline)

        self.caption_label = QLabel(label)
        self.caption_label.setFont(ui_font(9))
        self.caption_label.setStyleSheet(
            f"color: {TEXT_MUTED}; background: transparent;"
        )
        layout.addWidget(self.caption_label, 0, Qt.AlignBaseline)

        self.setTone(tone)

    def setValue(self, value, label=None):
        self.value_label.setText(value)
        self.value_label.setVisible(bool(value))
        if label is not None:
            self.caption_label.setText(label)
        self.caption_label.setVisible(bool(self.caption_label.text()))

    def setTone(self, tone):
        colour = self.TONES.get(tone, TEXT)
        self.value_label.setStyleSheet(f"color: {colour}; background: transparent;")


class PercentMeter(QWidget):
    """A figure, a bar, and what the bar is a fraction of.

    Used where a count is only meaningful against a total, such as how much of
    a search survived filtering. The bar makes the proportion readable at a
    glance and makes it obvious that this is a reading, not a control.
    """

    def __init__(self, parent=None, track_width=120):
        super().__init__(parent)
        self.track_width = track_width
        self.fraction = 0.0
        self.tone = POSITIVE

        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(8)

        self.value_label = QLabel("")
        self.value_label.setFont(mono_font(11, QFont.DemiBold))
        self.value_label.setStyleSheet(f"color: {TEXT}; background: transparent;")
        layout.addWidget(self.value_label, 0, Qt.AlignVCenter)

        self.bar = _MeterBar(self)
        self.bar.setFixedSize(track_width, 8)
        layout.addWidget(self.bar, 0, Qt.AlignVCenter)

        self.caption_label = QLabel("")
        self.caption_label.setFont(ui_font(9))
        self.caption_label.setStyleSheet(
            f"color: {TEXT_MUTED}; background: transparent;"
        )
        layout.addWidget(self.caption_label, 0, Qt.AlignVCenter)

    def setReading(self, kept, total, noun="kept"):
        self.fraction = (kept / total) if total else 0.0
        self.tone = POSITIVE if kept else CAUTION
        self.value_label.setText(f"{kept:,} {noun}")
        share = self.fraction * 100
        precision = 1 if 0 < share < 10 else 0
        self.caption_label.setText(f"{share:.{precision}f}% of {total:,}")
        self.bar.update()


class _MeterBar(QWidget):
    """The bar itself. Drawn rather than styled so a 2% fill still shows."""

    def __init__(self, meter):
        super().__init__(meter)
        self.meter = meter

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.Antialiasing)
        radius = self.height() / 2.0
        track = QRectF(0, 0, self.width(), self.height())
        painter.setPen(Qt.NoPen)
        painter.setBrush(QColor(WELL))
        painter.drawRoundedRect(track, radius, radius)

        fraction = max(0.0, min(1.0, self.meter.fraction))
        if fraction > 0:
            # A small fraction still has to be visible, but rounding a short
            # fill by half its height would turn it into a dot, so the corner
            # radius shrinks with the fill.
            width = max(3.0, self.width() * fraction)
            corner = min(radius, width / 2.0)
            painter.setBrush(QColor(self.meter.tone))
            painter.drawRoundedRect(
                QRectF(0, 0, width, self.height()), corner, corner
            )
        painter.end()


def readout_separator():
    """A hairline that marks where the controls stop and the figures start."""
    line = QFrame()
    line.setFrameShape(QFrame.VLine)
    line.setFixedWidth(1)
    line.setStyleSheet(f"background-color: {HAIRLINE}; border: none;")
    return line


def page_header(title, purpose):
    """The band at the top of every page: what this tool is, and what it does."""
    header = QFrame()
    header.setObjectName("PageHeader")
    layout = QVBoxLayout(header)
    layout.setContentsMargins(28, 20, 28, 18)
    layout.setSpacing(4)

    title_label = QLabel(title)
    title_label.setObjectName("PageTitle")
    layout.addWidget(title_label)

    purpose_label = QLabel(purpose)
    purpose_label.setObjectName("PagePurpose")
    purpose_label.setWordWrap(True)
    layout.addWidget(purpose_label)

    header.title_label = title_label
    header.purpose_label = purpose_label
    return header


# --------------------------------------------------------------------------
# Sequence rendering
# --------------------------------------------------------------------------


class SequenceDelegate(QStyledItemDelegate):
    """Paints DNA columns one base at a time in the alignment-viewer colours.

    A cell opts in by holding a string of A/C/G/T. Setting the Qt.UserRole of an
    item to a zero-based index marks that base as substituted, which is how a
    mismatch variant shows which position was changed and to what.
    """

    MISMATCH_ROLE = Qt.UserRole + 17

    def __init__(self, columns, parent=None, point_size=9):
        super().__init__(parent)
        self.columns = set(columns)
        self.font = mono_font(point_size)
        self.metrics = QFontMetricsF(self.font)
        self.advance = self.metrics.horizontalAdvance("G")
        self._colors = {k: QColor(v) for k, v in BASE_COLORS.items()}

    def _sequence(self, index):
        if index.column() not in self.columns:
            return None
        text = index.data(Qt.DisplayRole)
        if not isinstance(text, str) or not text:
            return None
        if set(text.upper()) - set("ACGTN"):
            return None
        return text.upper()

    def sizeHint(self, option, index):
        sequence = self._sequence(index)
        if sequence is None:
            return super().sizeHint(option, index)
        return QSize(
            int(self.advance * len(sequence)) + 22, int(self.metrics.height()) + 8
        )

    def paint(self, painter, option, index):
        sequence = self._sequence(index)
        if sequence is None:
            super().paint(painter, option, index)
            return

        # Let the style draw the row exactly as it would normally, including the
        # per-gene banding colour and the selection, then paint the bases over
        # it. Blanking the text is what stops Qt drawing the sequence twice.
        option = QStyleOptionViewItem(option)
        self.initStyleOption(option, index)
        option.text = ""
        widget = option.widget
        style = widget.style() if widget is not None else QApplication.style()

        painter.save()
        style.drawControl(QStyle.CE_ItemViewItem, option, painter, widget)

        painter.setFont(self.font)
        painter.setRenderHint(QPainter.TextAntialiasing, True)

        mismatch_at = index.data(self.MISMATCH_ROLE)
        baseline = option.rect.y() + (option.rect.height() + self.metrics.ascent()
                                      - self.metrics.descent()) / 2.0
        x = option.rect.x() + 10.0

        for position, base in enumerate(sequence):
            if position == mismatch_at:
                painter.fillRect(
                    QRectF(
                        x - 1.0,
                        option.rect.y() + 2.0,
                        self.advance + 2.0,
                        option.rect.height() - 4.0,
                    ),
                    QColor(ACCENT_SOFT if option.state & QStyle.State_Selected
                           else "#F7E9CE"),
                )
            painter.setPen(self._colors.get(base, self._colors["N"]))
            painter.drawText(QRectF(x, baseline - self.metrics.ascent(),
                                    self.advance + 2.0, self.metrics.height()),
                             Qt.AlignLeft | Qt.AlignVCenter, base)
            x += self.advance

        painter.restore()


def sequence_legend():
    """A four-swatch key for the base colours, so the table needs no caption."""
    strip = QWidget()
    layout = QHBoxLayout(strip)
    layout.setContentsMargins(0, 0, 0, 0)
    layout.setSpacing(10)
    for base in "ACGT":
        swatch = QLabel(base)
        swatch.setFont(mono_font(9, QFont.Bold))
        swatch.setStyleSheet(
            f"color: {BASE_COLORS[base]}; background: transparent; padding: 0px;"
        )
        layout.addWidget(swatch)
    caption = QLabel("bases")
    caption.setObjectName("FieldLabel")
    layout.addWidget(caption)
    layout.addStretch()
    return strip
