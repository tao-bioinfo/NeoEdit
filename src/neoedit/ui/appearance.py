"""Application-wide appearance settings."""
from __future__ import annotations

import os

from PySide6.QtCore import QSettings, Qt
from PySide6.QtGui import QColor, QPalette
from PySide6.QtWidgets import QApplication

THEME_KEY = "appearance/theme"


def app_settings() -> QSettings:
    return QSettings("neoedit", os.environ.get("NEOEDIT_SETTINGS", "neoedit"))


def apply_theme(app: QApplication, theme: str) -> None:
    light = theme == "light"
    hints = app.styleHints()
    if hasattr(hints, "setColorScheme") and app.platformName() in ("cocoa", "windows"):
        hints.setColorScheme(Qt.ColorScheme.Light if light else Qt.ColorScheme.Unknown)
        return

    # Older Qt versions and other platforms can use a light widget palette.
    system_style = app.property("neoeditSystemStyle")
    if light and system_style is None:
        app.setProperty("neoeditSystemStyle", app.style().objectName())
        app.setStyle("Fusion")
        app.setPalette(QPalette(QColor("#efefef")))
    elif not light and system_style is not None:
        app.setStyle(system_style)
        app.setPalette(QPalette())
        app.setProperty("neoeditSystemStyle", None)
