"""Settings window generated from the configuration file (~/tomography/tomography.cfg).

Every entry of the file is shown in a tab of its section. The widget follows the value:
a check box for True/False, a choice list for the named options of config.py, a spin box
for integers and a text field otherwise (numbers in any notation, lists, paths). The
comment lines above an entry are its tooltip. Apply passes the values to the main
window; Save also writes them into the file, keeping comments and order.
"""
import re

from pytomo import config
from pytomo.utils.config_io import parse_value
from .qt import (QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFormLayout, QLineEdit,
                 QScrollArea, QSpinBox, QTabWidget, QVBoxLayout, QWidget)

CHOICES = {'solver': config.SOLVERS, 'ratiosolver': config.RATIOSOLVERS,
           'regularization': config.REGULARIZATIONS, 'transform_index': config.TRANSFORMS,
           'diagnostic': config.DIAGNOSTICS, 'solver_precision': ('float64', 'float32')}
ENTRY = re.compile(r'^(\s*)([A-Za-z_]\w*)(\s*=\s*)(.*?)\s*$')


def parse_config_file(path):
    """[(section, [(key, value text, comment)])] in the order of the file; keys in lower
    case as configparser (read_config) returns them."""
    sections, comment = [], []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith('['):
                sections.append((s.strip('[]'), []))
                comment = []
            elif s.startswith('#') or s.startswith(';'):
                comment.append(s.lstrip('#; '))
            elif ENTRY.match(line) and sections:
                key, text = ENTRY.match(line).group(2, 4)
                sections[-1][1].append((key.lower(), text, '\n'.join(comment)))
                comment = []
            elif not s:
                comment = []
    return sections


def write_config_file(path, texts):
    """Replace the values of the entries `texts` (lower case key -> text) in the file."""
    with open(path) as f:
        lines = f.readlines()
    for i, line in enumerate(lines):
        m = ENTRY.match(line)
        if m and m.group(2).lower() in texts:
            lines[i] = m.group(1) + m.group(2) + m.group(3) + texts[m.group(2).lower()] + '\n'
    with open(path, 'w') as f:
        f.writelines(lines)


def value_text(value, text):
    """Text for a setting value; the text of the file if it still describes the value."""
    if text is not None and _same(parse_value(text), value):
        return text
    if isinstance(value, (list, tuple)):
        return '[' + ', '.join(map(str, value)) + ']'
    return str(value)


def _same(a, b):
    try:
        return bool(a == b) if not hasattr(a == b, '__len__') else list(a) == list(b)
    except Exception:
        return False


class ConfigWindow(QDialog):
    """apply(values) is called with the parsed values on Apply and Save."""

    def __init__(self, path, setting, apply, parent=None):
        super().__init__(parent)
        self.setWindowTitle('Configuration - ' + path)
        self.path, self.apply_callback = path, apply
        self.widgets = {}
        tabs = QTabWidget(self)
        for section, entries in parse_config_file(path):
            form_widget = QWidget()
            form = QFormLayout(form_widget)
            for key, text, comment in entries:
                value = setting.get(key, parse_value(text))
                w = self._widget(key, value, value_text(value, text))
                if comment:
                    w.setToolTip(comment)
                form.addRow(key, w)
                self.widgets[key] = w
            scroll = QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setWidget(form_widget)
            tabs.addTab(scroll, section)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Save
                                   | QDialogButtonBox.StandardButton.Apply
                                   | QDialogButtonBox.StandardButton.Close)
        buttons.button(QDialogButtonBox.StandardButton.Apply).clicked.connect(self.apply)
        buttons.button(QDialogButtonBox.StandardButton.Save).clicked.connect(self.save)
        buttons.rejected.connect(self.close)
        layout = QVBoxLayout(self)
        layout.addWidget(tabs)
        layout.addWidget(buttons)
        self.resize(640, 560)
        self.initial = self.texts()

    @staticmethod
    def _widget(key, value, text):
        if key in CHOICES:
            w = QComboBox()
            w.addItems(CHOICES[key])
            w.setCurrentText(str(value))
        elif isinstance(value, bool):
            w = QCheckBox()
            w.setChecked(value)
        elif isinstance(value, int):
            w = QSpinBox()
            w.setRange(-10**9, 10**9)
            w.setValue(value)
        else:
            w = QLineEdit(text)
        return w

    def texts(self):
        """Current entries as file text."""
        out = {}
        for key, w in self.widgets.items():
            if isinstance(w, QComboBox):
                out[key] = w.currentText()
            elif isinstance(w, QCheckBox):
                out[key] = str(w.isChecked())
            elif isinstance(w, QSpinBox):
                out[key] = str(w.value())
            else:
                out[key] = w.text()
        return out

    def changed(self):
        """Parsed values of the entries changed since the window was opened."""
        return {k: parse_value(t) for k, t in self.texts().items()
                if not _same(parse_value(t), parse_value(self.initial[k]))}

    def values(self):
        return {k: parse_value(t) for k, t in self.texts().items()}

    def apply(self):
        self.apply_callback(self.values())

    def save(self):
        write_config_file(self.path, self.texts())
        self.apply()
