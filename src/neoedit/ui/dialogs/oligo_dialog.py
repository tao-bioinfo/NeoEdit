from __future__ import annotations

from html import escape
from itertools import islice

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (QComboBox, QDialog, QDialogButtonBox, QFormLayout,
                               QLabel, QLineEdit, QSpinBox, QTextBrowser, QTextEdit, QVBoxLayout)

from ...analysis.oligo_alignment import oligo_hits
from ...genome.projection import RefProjection


class OligoDialog(QDialog):
    siteSelected = Signal(int, int, int)  # row, start column, exclusive end column
    MAX_HITS = 100

    def __init__(self, model, initial_row: int, parent=None):
        super().__init__(parent)
        self.setWindowTitle("PCR primers/Oligos")
        self.resize(730, 510)
        self.model = model
        self._spans = []

        layout = QVBoxLayout(self)
        form = QFormLayout()
        layout.addLayout(form)
        self.template = QComboBox()
        self.template.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        for i, row in enumerate(model.rows):
            self.template.addItem(f"{i + 1}. {row.name}", i)
        self.template.setCurrentIndex(initial_row)
        self.forward = QLineEdit()
        self.reverse = QLineEdit()
        self.reverse.setPlaceholderText("Leave blank to search both strands for a single oligo")
        self.mismatches = QSpinBox()
        self.mismatches.setRange(0, 99)
        form.addRow("Template", self.template)
        form.addRow("Forward / oligo (5′→3′)", self.forward)
        form.addRow("Reverse (5′→3′)", self.reverse)
        form.addRow("Maximum mismatches", self.mismatches)

        buttons = QDialogButtonBox(QDialogButtonBox.Close)
        buttons.rejected.connect(self.reject)
        self.align_btn = buttons.addButton("Align", QDialogButtonBox.ActionRole)
        self.align_btn.setDefault(True)
        self.align_btn.clicked.connect(self.run)
        layout.addWidget(buttons)
        layout.addWidget(QLabel("Click a position to select it in the grid.   | = compatible   . = mismatch"))
        self.results = QTextBrowser()
        self.results.setOpenLinks(False)
        self.results.setLineWrapMode(QTextEdit.NoWrap)
        self.results.anchorClicked.connect(lambda url: self._select(int(url.fragment())))
        layout.addWidget(self.results, 1)
        self.forward.setFocus()

        self.template.currentIndexChanged.connect(self._clear)
        self.forward.textChanged.connect(self._clear)
        self.reverse.textChanged.connect(self._clear)
        self.mismatches.valueChanged.connect(self._clear)

    def _clear(self):
        self._spans.clear()
        self.results.clear()

    def _select(self, index):
        self.siteSelected.emit(self.template.currentData(), *self._spans[index])

    def _link(self, projection, start, end):
        self._spans.append(projection.span_to_cols(start, end))
        return f'<a href="#{len(self._spans) - 1}">{start + 1}–{end}</a>'

    def _format_hit(self, seq, projection, name, strand, hit):
        pos = self._link(projection, hit.start, min(hit.end, len(seq)))
        left = seq[max(0, hit.start - 8):hit.start]
        right = seq[hit.end:hit.end + 8]
        if hit.end > len(seq):
            pos += " + " + self._link(projection, 0, hit.end - len(seq)) + " (across origin)"
            left = right = ""
        pad = " " * len(left)
        label = name if strand == 1 else "Rev. comp."
        lines = (f"Template    {left}{hit.site}{right}\n"
                 f"            {pad}{hit.marks}\n"
                 f"{label:<12}{pad}{hit.query}")
        return (f"<p>{pos} · Mismatches: {hit.marks.count('.')}</p>"
                f"<pre>{escape(lines)}</pre>")

    def run(self):
        self._clear()
        row = self.model.rows[self.template.currentData()]
        seq = row.ungapped().upper()
        if not seq:
            self.results.setPlainText("The selected template has no residues.")
            return
        fwd, rev = self.forward.text(), self.reverse.text().strip()
        if rev:
            queries = [("Forward", fwd, 1), ("Reverse", rev, -1)]
        else:
            queries = [("Oligo", fwd, 1), ("Oligo", fwd, -1)]

        projection = RefProjection(row.seq)
        blocks = []
        for name, query, strand in queries:
            title = name + (" (+)" if strand == 1 else " (−, reverse complement)")
            blocks.append(f"<h3>{title}</h3>")
            matches = oligo_hits(seq, query, strand, circular=self.model.circular,
                                 max_mismatches=self.mismatches.value())
            try:
                hits = list(islice(matches, self.MAX_HITS + 1))
            except ValueError as exc:
                self._clear()
                self.results.setPlainText(f"{name}: {exc}")
                return
            if not hits:
                blocks.append("<p>No matches.</p>")
            for hit in hits[:self.MAX_HITS]:
                blocks.append(self._format_hit(seq, projection, name, strand, hit))
            if len(hits) > self.MAX_HITS:
                blocks.append(f"<p>Showing the first {self.MAX_HITS} matches on this strand.</p>")
        self.results.setHtml("".join(blocks))
        if self._spans:
            self._select(0)
