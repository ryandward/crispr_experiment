"""Barcoder Suite: the desktop front end for the CRISPR guide design toolkit.

The window is a fixed navigation rail beside a stack of tool pages. Every tool
stays one click away at all times, and each page states what it does in its own
header, so the suite can be learned without a manual.
"""

import os
import subprocess
import sys

from PyQt5.QtCore import Qt
from PyQt5.QtGui import QIcon
from PyQt5.QtWidgets import (
    QApplication,
    QButtonGroup,
    QFrame,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "assets"))

from assets import theme
from assets.assembly_finder_gui import AssemblyFinderGUI
from assets.design_mismatches_spy_gui import MismatchDesignerGUI
from assets.find_guides_gui import FindGuidesGUI
from assets.guide_schematic import GuideSchematic

os.environ["COLUMNS"] = str(120)

REPO_ROOT = os.path.abspath(os.path.dirname(__file__))


class NavRail(QFrame):
    """The permanent left rail. It owns navigation; pages never navigate."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("NavRail")
        self.setFixedWidth(228)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 24, 0, 16)
        layout.setSpacing(0)

        wordmark = QLabel("Barcoder")
        wordmark.setObjectName("NavWordmark")
        wordmark.setContentsMargins(18, 0, 18, 0)
        layout.addWidget(wordmark)

        tagline = QLabel("CRISPR guide design")
        tagline.setObjectName("NavTagline")
        tagline.setContentsMargins(18, 2, 18, 0)
        layout.addWidget(tagline)

        layout.addSpacing(26)

        self.group = QButtonGroup(self)
        self.group.setExclusive(True)
        self._layout = layout

    def add_group(self, label):
        heading = QLabel(label)
        heading.setObjectName("NavGroup")
        heading.setContentsMargins(0, 10, 0, 6)
        self._layout.addWidget(heading)

    def add_item(self, label, index, on_click):
        button = QPushButton(label)
        button.setCheckable(True)
        button.setCursor(Qt.PointingHandCursor)
        button.clicked.connect(lambda: on_click(index))
        self.group.addButton(button, index)
        self._layout.addWidget(button)
        return button

    def finish(self, footnote):
        self._layout.addStretch()
        note = QLabel(footnote)
        note.setObjectName("NavFootnote")
        note.setContentsMargins(18, 0, 18, 0)
        note.setWordWrap(True)
        self._layout.addWidget(note)

    def select(self, index):
        button = self.group.button(index)
        if button is not None:
            button.setChecked(True)


class OverviewPage(QWidget):
    """What the suite is for, and the order the tools are meant to be used in.

    The stages really are sequential, so they are numbered; a variant library
    cannot be designed before the guides it varies exist.
    """

    STAGES = [
        (
            "Fetch a genome",
            "Pull an annotated assembly straight from NCBI by accession, or point "
            "the suite at a GenBank file you already have. Circular replicons are "
            "recognised from the file, not assumed.",
        ),
        (
            "Design guides",
            "Find every spacer in the genome next to your PAM, align all of them "
            "back against it to count off-target sites, and attach each one to the "
            "gene it lands in with its offset into that gene.",
        ),
        (
            "Tune activity",
            "Take the guides you kept and generate single-base mismatch variants "
            "across a predicted activity range, so one gene gets a knockdown series "
            "rather than a single on/off reagent.",
        ),
    ]

    def __init__(self, parent=None):
        super().__init__(parent)

        page = QVBoxLayout(self)
        page.setContentsMargins(0, 0, 0, 0)
        page.setSpacing(0)
        page.addWidget(
            theme.page_header(
                "A guide library, end to end",
                "Barcoder turns an annotated genome into an ordered set of CRISPRi "
                "spacers, with the off-target and gene-context evidence attached to "
                "every row it gives you.",
            )
        )

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        body = QWidget()
        body_layout = QVBoxLayout(body)
        body_layout.setContentsMargins(28, 24, 28, 28)
        body_layout.setSpacing(16)

        hero = theme.Card(
            "A guide, and the series built from it",
            "Drawn from the Zymomonas mobilis assembly that ships with the "
            "repository. The variants below are scored as you look at them, by the "
            "same function the command line tools use.",
        )
        hero.add(GuideSchematic())
        body_layout.addWidget(hero)

        stages = QHBoxLayout()
        stages.setSpacing(16)
        for number, (title, text) in enumerate(self.STAGES, start=1):
            card = theme.Card(title, text, step=number)
            card.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Minimum)
            stages.addWidget(card, 1)
        body_layout.addLayout(stages)

        note = QLabel(
            "Guides are written as tab-separated values at every stage, so the "
            "suite drops into an existing analysis without an export step."
        )
        note.setObjectName("CardNote")
        note.setWordWrap(True)
        body_layout.addWidget(note)

        body_layout.addStretch()
        scroll.setWidget(body)
        page.addWidget(scroll, 1)


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Barcoder Suite")
        # Below this the parameter grids start clipping rather than reflowing.
        self.setMinimumSize(1040, 720)
        self.resize(1360, 900)

        icon_path = os.path.join(REPO_ROOT, "assets", "barcoder_icon.png")
        if os.path.exists(icon_path):
            self.setWindowIcon(QIcon(icon_path))

        root = QWidget()
        root_layout = QHBoxLayout(root)
        root_layout.setContentsMargins(0, 0, 0, 0)
        root_layout.setSpacing(0)

        self.stacked_widget = QStackedWidget()
        self.stacked_widget.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

        self.overview_page = OverviewPage()
        self.find_guides_page = FindGuidesGUI()
        self.mismatch_designer_page = MismatchDesignerGUI()
        self.assembly_page = AssemblyFinderGUI()

        for page in (
            self.overview_page,
            self.find_guides_page,
            self.mismatch_designer_page,
            self.assembly_page,
        ):
            self.stacked_widget.addWidget(page)

        self.rail = NavRail()
        self.rail.add_group("Workflow")
        self.rail.add_item("Overview", 0, self.show_page)
        self.rail.add_item("Design guides", 1, self.show_page)
        self.rail.add_item("Tune activity", 2, self.show_page)
        self.rail.add_group("Data")
        self.rail.add_item("Fetch genomes", 3, self.show_page)
        self.rail.add_group("Software")
        self.update_button = self.rail.add_item("Check for updates", -1, lambda _: None)
        self.update_button.setCheckable(False)
        self.update_button.clicked.connect(self.perform_git_pull)
        self.rail.finish("Guide design for bacterial CRISPRi.\nTab-separated in, tab-separated out.")

        root_layout.addWidget(self.rail)
        root_layout.addWidget(self.stacked_widget, 1)
        self.setCentralWidget(root)

        self.show_page(0)

    def show_page(self, index):
        self.stacked_widget.setCurrentIndex(index)
        self.rail.select(index)

    def perform_git_pull(self):
        try:
            result = subprocess.run(
                ["git", "pull"],
                cwd=REPO_ROOT,
                capture_output=True,
                text=True,
                check=True,
            )
            QMessageBox.information(self, "Software updated", result.stdout.strip())
            restart = QMessageBox.question(
                self,
                "Restart to finish",
                "The update is in place. Restart Barcoder now?",
                QMessageBox.Yes | QMessageBox.No,
            )
            if restart == QMessageBox.Yes:
                self.relaunch_app()
        except subprocess.CalledProcessError as e:
            QMessageBox.critical(
                self, "Update failed", f"git pull reported:\n\n{e.stderr.strip()}"
            )
        except Exception as e:
            QMessageBox.critical(self, "Update failed", str(e))

    def relaunch_app(self):
        try:
            subprocess.Popen([sys.executable] + sys.argv)
            QApplication.quit()
        except Exception as e:
            QMessageBox.critical(self, "Restart failed", str(e))


def main():
    QApplication.setAttribute(Qt.AA_EnableHighDpiScaling, True)
    QApplication.setAttribute(Qt.AA_UseHighDpiPixmaps, True)

    app = QApplication(sys.argv)
    theme.apply_theme(app)

    window = MainWindow()
    window.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
