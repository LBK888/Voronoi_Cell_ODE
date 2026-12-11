"""Keep the light application chrome readable under Windows dark mode."""

from PyQt6.QtGui import QColor, QPalette


def configure_light_theme(app):
    # Native dark controls otherwise mix with our fixed light stylesheets.
    # The code editors supply their own dark Base/Text colors afterwards.
    if app.style().objectName().lower() != 'fusion':
        app.setStyle('Fusion')
    palette = QPalette()
    for role, color in {
        'Window': '#f3f5f7', 'WindowText': '#374151',
        'Base': '#ffffff', 'AlternateBase': '#eef3f7', 'Text': '#374151',
        'Button': '#f3f5f7', 'ButtonText': '#374151',
        'ToolTipBase': '#ffffff', 'ToolTipText': '#374151',
        'Highlight': '#1A6FB5', 'HighlightedText': '#ffffff',
        'Link': '#1A6FB5', 'LinkVisited': '#6D3BBF',
        'Light': '#ffffff', 'Midlight': '#e8edf2', 'Mid': '#cbd5df',
        'Dark': '#9aa8b6', 'Shadow': '#52606d', 'PlaceholderText': '#6b7280',
    }.items():
        palette.setColor(getattr(QPalette.ColorRole, role), QColor(color))
    for role in ('WindowText', 'Text', 'ButtonText'):
        palette.setColor(QPalette.ColorGroup.Disabled,
                         getattr(QPalette.ColorRole, role), QColor('#6b7280'))
    app.setPalette(palette)
