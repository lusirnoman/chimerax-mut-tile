"""Run with ChimeraX's bundled Python, using real Qt signals without a session."""
import os
from types import SimpleNamespace
import unittest
from unittest.mock import Mock

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from Qt.QtWidgets import QApplication, QCheckBox, QLineEdit, QListWidget
    from src.tool import MutTileTool
except ModuleNotFoundError as e:
    if e.name not in {"Qt", "chimerax"}:
        raise
    raise unittest.SkipTest("Requires ChimeraX's bundled Python and Qt") from e


class TestSiteList(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def test_add_sites_selects_first_requested_site_even_if_already_listed(self):
        sites = QListWidget()
        tool = SimpleNamespace(sites=sites, entry=QLineEdit())
        tool.entry.setText("/A:3,B:4,/A:5")
        MutTileTool.add_sites(tool)
        self.assertEqual(sites.currentItem().text(), "/A:3")
        tool.entry.setText("B:4")
        MutTileTool.add_sites(tool)
        self.assertEqual(sites.currentItem().text(), "/B:4")
        self.assertEqual(sites.count(), 3)
        tool.entry.setText("A:5,B:6")
        MutTileTool.add_sites(tool)
        self.assertEqual(sites.currentItem().text(), "/A:5")
        self.assertEqual([sites.item(i).text() for i in range(sites.count())],
                         ["/A:3", "/B:4", "/A:5", "/B:6"])

    def test_expanding_sites_refreshes_with_unchanged_selection(self):
        for show_all in (False, True):
            with self.subTest(show_all=show_all):
                tool = SimpleNamespace(sites=QListWidget(), entry=QLineEdit(), all=QCheckBox(), on_change=Mock())
                tool.sites.addItem("/A:1")
                tool.sites.setCurrentRow(0)
                tool.all.setChecked(show_all)
                tool.sites.currentRowChanged.connect(lambda _: tool.on_change())
                tool.entry.setText("A:1,A:2")
                MutTileTool.add_sites(tool)
                self.assertEqual(tool.sites.currentRow(), 0)
                tool.on_change.assert_called_once_with()
                # Re-entering the same list must not rebuild the comparison.
                tool.entry.setText("A:1,A:2")
                MutTileTool.add_sites(tool)
                tool.on_change.assert_called_once_with()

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
