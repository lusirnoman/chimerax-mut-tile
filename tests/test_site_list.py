"""Run with ChimeraX's bundled Python, using real Qt signals without a session."""
import os
from types import SimpleNamespace
import unittest
from unittest.mock import Mock

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from Qt.QtWidgets import QApplication, QListWidget
    from src.tool import MutTileTool
except ModuleNotFoundError as e:
    if e.name not in {"Qt", "chimerax"}:
        raise
    raise unittest.SkipTest("Requires ChimeraX's bundled Python and Qt") from e


class TestSiteList(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def test_removal_refreshes_once_with_only_the_remaining_sites(self):
        for index in range(3):
            with self.subTest(index=index):
                sites = QListWidget()
                items = ["/A:1", "/A:2", "/A:3"]
                sites.addItems(items)
                sites.setCurrentRow(index)
                snapshots = []

                def refresh():
                    snapshots.append([sites.item(i).text() for i in range(sites.count())])

                tool = SimpleNamespace(sites=sites, on_change=refresh)
                sites.currentRowChanged.connect(lambda _: tool.on_change())
                MutTileTool.remove_site(tool)
                self.assertEqual(snapshots, [items[:index] + items[index+1:]])
                self.assertFalse(sites.signalsBlocked())

    def test_final_removal_restores_scene(self):
        sites = QListWidget()
        sites.addItem("/A:1")
        sites.setCurrentRow(0)
        session = SimpleNamespace(_muttile=Mock())
        tool = SimpleNamespace(sites=sites, session=session, status=Mock(), on_change=Mock())
        sites.currentRowChanged.connect(lambda _: tool.on_change())
        MutTileTool.remove_site(tool)
        tool.on_change.assert_not_called()
        session._muttile.close.assert_called_once_with()
        tool.status.clear.assert_called_once_with()
