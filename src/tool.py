from Qt.QtCore import Qt, QLocale
from Qt.QtWidgets import (QAbstractItemView, QCheckBox, QComboBox, QDoubleSpinBox, QSpinBox,
    QHBoxLayout, QLabel, QLineEdit, QListWidget, QPushButton, QTableWidget,
    QTableWidgetItem, QVBoxLayout, QHeaderView)
from chimerax.atomic import AtomicStructure
from chimerax.core.errors import UserError
from chimerax.core.tools import ToolInstance
from chimerax.map import Volume
from chimerax.ui import MainToolWindow
from .cmd import originals, muttile, clear, active
from .inputs import DEFAULT_RADIUS, DEFAULT_FLANK, DEFAULT_MAP_RANGE, parse_sites


def localized(english, chinese):
    """Use the Qt system UI language. Commands and atom specs are language independent."""
    languages = QLocale.system().uiLanguages()
    language = languages[0] if languages else QLocale.system().name()
    return chinese if language.lower().startswith('zh') else english


class MutTileTool(ToolInstance):
    SESSION_SAVE = False
    SESSION_ENDURING = False

    def __init__(self, session, name):
        super().__init__(session, name)
        self.tool_window = MainToolWindow(self)
        layout = QVBoxLayout(self.tool_window.ui_area)
        layout.addWidget(QLabel(localized("Select structures and assign each its registered density map.", "选中要比较的结构，并为每个结构指定已配准的密度图。")))
        self.table = t = QTableWidget(0, 2)
        t.setHorizontalHeaderLabels([localized("Structure", "结构模型"), localized("Paired density map", "配对密度图")])
        t.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        t.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        t.verticalHeader().hide()
        layout.addWidget(t)
        def row(*widgets):
            line = QHBoxLayout()
            for widget in widgets:
                line.addWidget(widget)
            layout.addLayout(line)
        def button(label, func):
            b = QPushButton(label)
            b.clicked.connect(lambda _: self.guard(func))
            return b
        self.ref = QComboBox()
        row(button(localized("Refresh models", "刷新模型"), self.refresh), QLabel(localized("Reference", "参考模型")), self.ref)
        self.entry = QLineEdit()
        self.entry.setPlaceholderText(localized("/A:120 or /A:120,/B:85", "/A:120 或 /A:120,/B:85"))
        self.entry.returnPressed.connect(lambda: self.guard(self.add_sites))
        row(self.entry, button(localized("Add site", "添加位点"), self.add_sites))
        self.sites = QListWidget()
        self.sites.setMaximumHeight(90)
        layout.addWidget(self.sites)
        row(button(localized("Previous", "上一处"), lambda: self.navigate(-1)),
            button(localized("Next", "下一处"), lambda: self.navigate(1)),
            button(localized("Remove site", "移除位点"), self.remove_site))
        self.radius = QDoubleSpinBox()
        self.radius.setRange(.1, 1000)
        self.radius.setValue(DEFAULT_RADIUS)
        self.radius.setSuffix(" Å")
        self.radius.setToolTip(localized("Select whole amino acids near any target atom, including other chains.", "按目标残基任一原子计距，选取各链中空间邻近的整氨基酸。"))
        self.flank = QSpinBox()
        self.flank.setRange(0, 1000)
        self.flank.setValue(DEFAULT_FLANK)
        self.flank.setToolTip(localized("Extend along each peptide segment until a chain end or break.", "沿每段肽链的两端延伸，遇链端或主链断点停止。"))
        self.map_range = QDoubleSpinBox()
        self.map_range.setRange(.1, 1000)
        self.map_range.setValue(DEFAULT_MAP_RANGE)
        self.map_range.setSuffix(" Å")
        self.map_range.setToolTip(localized("Keep density within this distance of any displayed residue atom.", "保留距最终显示残基的任一原子在此范围内的密度。"))
        row(QLabel(localized("Residue radius", "残基邻域半径")), self.radius,
            QLabel(localized("Flank per end", "每端延伸残基数")), self.flank)
        self.all = QCheckBox(localized("Show all listed sites", "展示列表中全部位点"))
        self.all.setToolTip(localized("Tile a row per model and a column per site. Rotate and zoom around each residue.", "平铺时每个模型占一行，每个位点占一列。各格围绕自己的位点同步旋转和缩放。"))
        row(QLabel(localized("Density range", "密度范围")), self.map_range, self.all)
        self.align, self.tile = QCheckBox(localized("Align with Matchmaker", "Matchmaker 对齐")), QCheckBox(localized("Tile", "平铺"))
        self.align.setChecked(True)
        self.tile.setChecked(True)
        self.hb, self.cont = QCheckBox(localized("H-bonds", "氢键")), QCheckBox(localized("Contacts", "局部接触"))
        row(self.align, self.tile, self.hb, self.cont)
        row(button(localized("Apply", "应用比较"), self.apply), button(localized("Refit view", "重置取景"), lambda: active(session).reset()),
            button(localized("Restore source scene", "还原原场景"), lambda: clear(session)))
        self.status = QLabel("")
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        self.rows = []
        self.refresh()
        self.sites.currentRowChanged.connect(lambda _: self.on_change())
        self.all.toggled.connect(lambda _: self.on_change())
        self.tool_window.manage(placement='side')

    def guard(self, fn):
        try:
            return fn()
        except (ValueError, UserError) as e:
            self.status.setText(str(e))
            self.session.logger.warning(str(e))

    def on_change(self):
        if getattr(self.session, '_muttile', None) and self.sites.currentRow() >= 0:
            self.guard(self.apply)

    def refresh(self):
        previous = {m: (it.checkState(), box.currentData()) for m, it, box in self.rows}
        structures = originals(self.session, AtomicStructure)
        volumes = originals(self.session, Volume)
        self.table.blockSignals(True)
        self.table.setRowCount(0)
        self.rows = []
        for i, m in enumerate(structures):
            self.table.insertRow(i)
            item = QTableWidgetItem(f"{m.atomspec}  {m.name}")
            state, v = previous.get(m, (Qt.CheckState.Unchecked, None))
            item.setCheckState(state)
            box = QComboBox()
            box.addItem(localized("Choose a map", "请选择 map"), None)
            for vol in volumes:
                box.addItem(f"{vol.atomspec}  {vol.name}", vol)
                if vol is v:
                    box.setCurrentIndex(box.count()-1)
            self.table.setItem(i, 0, item)
            self.table.setCellWidget(i, 1, box)
            self.rows.append((m, item, box))
        self.table.blockSignals(False)
        if not hasattr(self, '_wired'):
            self.table.itemChanged.connect(self.update_ref)
            self._wired = True
        self.update_ref()

    def update_ref(self, *_):
        old = self.ref.currentData()
        self.ref.clear()
        for m, it, _ in self.rows:
            if it.checkState() == Qt.CheckState.Checked and not m.deleted:
                self.ref.addItem(it.text(), m)
                if m is old:
                    self.ref.setCurrentIndex(self.ref.count()-1)

    def add_sites(self):
        new = parse_sites(self.entry.text())
        count = self.sites.count()
        rows = {self.sites.item(i).text(): i for i in range(count)}
        for site in new:
            label = str(site)
            if label not in rows:
                rows[label] = self.sites.count()
                self.sites.addItem(label)
        self.entry.clear()
        selected = rows[str(new[0])]
        if selected != self.sites.currentRow():
            self.sites.setCurrentRow(selected)
        elif self.sites.count() != count and self.all.isChecked():
            # Appending sites with the same selection emits no Qt row change.
            self.on_change()

    def remove_site(self):
        row = self.sites.currentRow()
        if row >= 0:
            # Qt emits currentRowChanged before takeItem has removed the row.
            blocked = self.sites.blockSignals(True)
            try:
                self.sites.takeItem(row)
            finally:
                self.sites.blockSignals(blocked)
            if self.sites.count() and not blocked:
                self.on_change()
        if self.sites.count() == 0:
            clear(self.session)
            self.status.clear()

    def navigate(self, step):
        if self.sites.count():
            self.all.blockSignals(True)
            self.all.setChecked(False)
            self.all.blockSignals(False)
            self.sites.setCurrentRow((self.sites.currentRow()+step) % self.sites.count())

    def apply(self):
        if self.sites.count() == 0 and self.entry.text().strip():
            self.add_sites()
        chosen = [(m, box.currentData()) for m, it, box in self.rows
                  if it.checkState() == Qt.CheckState.Checked]
        if not chosen or any(not v or m.deleted or v.deleted for m, v in chosen):
            raise UserError(localized("Select structures and choose an open map for each.", "请勾选要比较的结构，并为每个结构选择一张已打开的 map。"))
        items = [self.sites.item(i).text() for i in range(self.sites.count())]
        if not items:
            raise UserError(localized("Add a reference site such as /A:120 first.", "请先添加一个位点，例如 /A:120。"))
        idx = max(0, self.sites.currentRow())
        # Keep command navigation in the same cyclic order as the GUI.
        sites = items[idx:] + items[:idx] if not self.all.isChecked() else items
        pairs = ','.join(f"{m.atomspec}={v.atomspec}" for m, v in chosen)
        muttile(self.session, models=[m for m, _ in chosen], ref=self.ref.currentData(),
                site=','.join(sites), maps=pairs, radius=self.radius.value(),
                flank=self.flank.value(), map_range=self.map_range.value(),
                align=self.align.isChecked(), tile=self.tile.isChecked(),
                mode='all' if self.all.isChecked() else 'current',
                hbonds=self.hb.isChecked(), contacts=self.cont.isChecked())
        if self.all.isChecked() and self.tile.isChecked() and len(sites) > 1:
            rows, cols = len(chosen), len(sites)
            self.status.setText(localized(
                f"{rows} models × {cols} sites ({rows*cols} tiles). One row per model, sites from left to right.",
                f"已显示 {rows} 个模型 × {cols} 个位点，共 {rows*cols} 格。每行一个模型，位点按列表顺序从左到右排列。"))
            return
        shown = ', '.join(sites) if self.all.isChecked() else sites[0]
        self.status.setText(localized(f"Showing {shown}. Map IDs are in the labels and residue mappings in the Log.",
                                      f"已显示 {shown}。每格的 map 编号见图中标签，映射详情见 Log。"))
