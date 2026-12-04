"""Disposable comparison scene. Only the preview groups receive tile transforms."""
import math
import numpy as np
from chimerax.core.models import Model
from chimerax.geometry import translation
from chimerax.graphics import OrthographicCamera
from .local import prepare


class Preview(Model):
    SESSION_SAVE = False
    SESSION_WARN = False
    _muttile_preview = True


class Comparison:
    def __init__(self, session):
        self.session = session
        self.root = None
        self.labels = []
        self.handlers = []
        self.hidden = set()
        self.bindings = []
        self.view = view = session.main_view
        self.original_camera = view.camera
        self.original_pivot = view.center_of_rotation.copy(), view.center_of_rotation_method
        self.original_planes = list(view.clip_planes.planes())
        self.camera = OrthographicCamera()
        self.camera.position = view.camera.position
        self.last = None

    def begin(self):
        self.view.camera = self.camera
        self.view.clip_planes.clear()
        self.view.center_of_rotation = (0, 0, 0)
        if self.session.ui.is_gui:
            mm = self.session.ui.mouse_modes
            for option, action, getter in [('mouse_button', 'left', mm.mode),
                    ('trackpad_action', 'two finger swipe', mm.trackpad_mode),
                    ('trackpad_action', 'twist', mm.trackpad_mode)]:
                mode = getter(action)
                if mode and mode.name == 'rotate independent':
                    regular = mm.named_mode('rotate')
                    mm.bind_mouse_mode(**{option: action}, mode=regular)
                    self.bindings.append((option, action, getter, mode, regular))
        self.handlers = [self.session.triggers.add_handler('new frame', self.update),
                         self.session.triggers.add_handler('remove models', self.removed),
                         self.session.triggers.add_handler('begin save session', self.before_save)]

    def before_save(self, *_):
        self.session.logger.info("MutTile restored the source scene before saving the session.")
        self.close()

    def removed(self, _, models):
        if self.root in models or any(m in models for m in (*self.options['models'], *self.options['pairs'].values())):
            self.close()

    def remove_labels(self):
        for label in self.labels:
            label.delete()
        self.labels.clear()

    def close(self):
        self.session._muttile = None
        for h in self.handlers:
            h.remove()
        self.handlers.clear()
        self.remove_labels()
        if self.root is not None and self.root.id is not None:
            self.session.models.close([self.root])
        for m in self.hidden:
            if not m.deleted and m.id is not None:
                m.display = True
        for option, action, getter, previous, temporary in self.bindings:
            if getter(action) is temporary:
                self.session.ui.mouse_modes.bind_mouse_mode(**{option: action}, mode=previous)
        self.bindings.clear()
        self.view.camera = self.original_camera
        self.view.center_of_rotation, self.view.center_of_rotation_method = self.original_pivot
        self.view.clip_planes.replace_planes(self.original_planes)
        self.view.redraw_needed = True

    def install(self, root, panels, options, index):
        old = self.root
        n = len(panels) if options['tile'] else 1
        if options['tile'] and options['mode'] == 'all' and len(options['sites']) > 1:
            # Row-major: models from top to bottom, requested sites left to right.
            rows, cols = len(options['models']), len(options['sites'])
        else:
            cols = math.ceil(math.sqrt(n))
            rows = math.ceil(n / cols)
        layout_changed = (old is None or (rows, cols) != (self.rows, self.cols) or
                          options['models'] != self.options['models'] or
                          any(options[k] != self.options[k] for k in ('tile', 'mode', 'radius', 'flank', 'map_range')))
        self.remove_labels()
        self.root, self.panels, self.options, self.index = root, panels, options, index
        if old is not None:
            self.session.models.close([old])
        for m in self.session.models.list():
            if len(m.id) == 1 and m.parent is self.session.models.scene_root_model and m is not root and m.display:
                self.hidden.add(m)
                m.display = False
        root.display = True
        self.rows, self.cols = rows, cols
        self.diameter = max(2, 2 * max(p[2] for p in panels))
        if layout_changed:
            self.fit()
        if self.session.ui.is_gui:
            from chimerax.label.label2d import label_create
            multi_grid = options['tile'] and options['mode'] == 'all' and len(options['sites']) > 1
            if multi_grid:
                from Qt.QtCore import Qt
                from Qt.QtGui import QFont, QFontMetrics
                font = QFont("Arial")
                font.setBold(True)
                font.setPixelSize(16)
                metrics = QFontMetrics(font)
                gw = self.session.ui.main_window.graphics_window
                cell_width = max(1, int(gw.width()/self.cols*.94))
            for i, (_, _, _, title) in enumerate(panels):
                row, col = divmod(i, self.cols)
                x = (col+.035)/self.cols if options['tile'] else .015
                y = 1 - (row+.10)/self.rows if options['tile'] else .96 - .04*i
                if multi_grid:
                    title = metrics.elidedText(title, Qt.TextElideMode.ElideRight, cell_width)
                    y = min(y, 1 - row/self.rows - 21/max(1, gw.height()))
                label = label_create(self.session, '', text=title, size=16, bold=True, xpos=x, ypos=y)
                if label is not None:
                    self.labels.append(label)
        self.last = None
        self.update()

    def fit(self):
        w, h = self.view.window_size
        self.last_fit = 1.28 * self.diameter * max(self.cols, self.rows*w/max(1, h))
        self.camera.field_width = self.last_fit
        orient = self.camera.position.zero_translation()
        self.camera.position = orient * translation((0, 0, 2*self.last_fit))
        self.camera.redraw_needed = True

    def reset(self):
        # Refit the comparison only. The camera orientation is retained.
        self.fit()
        self.update()

    def update(self, *_):
        cam = self.camera
        w, h = self.view.window_size
        stamp = (cam.position.matrix[:, :3].tobytes(), cam.field_width, w, h)
        if self.last == stamp:
            return
        self.last = stamp
        for i, (g, center, extent, title) in enumerate(self.panels):
            if g.deleted or g.id is None:
                continue
            row, col = divmod(i, self.cols)
            x = ((col+.5)/self.cols - .5) * cam.field_width
            y = (.5 - (row+.53)/self.rows) * cam.field_width * h/max(1, w)
            offset = cam.position.transform_vector((x, y, 0)) if self.options['tile'] else 0
            g.position = translation(offset - center)


def show_comparison(session, opts, index):
    root = Preview("MutTile", session)
    root.display = False
    session.models.add([root])
    state = getattr(session, '_muttile', None)
    try:
        panels = prepare(session, root, opts, index)
    except BaseException:
        session.models.close([root])
        raise
    try:
        if state is None:
            session._muttile = state = Comparison(session)
            state.begin()
        state.install(root, panels, opts, index)
    except BaseException:
        if state is not None:
            state.close()
        if root.id is not None:
            session.models.close([root])
        raise
    return root
