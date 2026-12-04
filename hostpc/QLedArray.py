import sys, math
from PyQt6.QtWidgets import QWidget, QApplication, QLabel
from PyQt6.QtGui import QPainter, QColor, QPen, QBrush, QFont, QPolygon
from PyQt6.QtCore import Qt, QPoint, QRect

class QLed(QWidget):
    def __init__(self,posx=12, posy=12, radius = 10, edgecolor = 'black', fillcolor = 'gray', textcolor= 'black', text = '' ,fontsize = 15,parent = None):
        super(QLed, self).__init__(parent)
        self.posx = posx
        self.posy = posy
        self.radius = radius
        self.edgecolor = edgecolor
        self.fillcolor = fillcolor
        self.textcolor = textcolor
        self.fontsize = fontsize
        self.text = text

    def paintEvent(self,event):
        painter = QPainter()
        painter.begin(self)
        # draw led with specified parameters
        painter.setPen(QColor(self.edgecolor))
        painter.setBrush(QColor(self.fillcolor))
        painter.drawEllipse(QPoint(self.posx, self.posy), self.radius, self.radius)

        font = QFont("Arial", self.fontsize, QFont.Weight.Bold)
        painter.setFont(font)

        rect = QRect( #define text position with a rectangle
            QPoint(self.posx - self.radius, self.posy - self.radius),     # start point of rectangle----- topleft point
            QPoint(self.posx + 10, self.posy + self.radius))              #  end point of rectangle----- rightbottom point
        painter.setPen(QColor(self.textcolor))
        painter.setBrush(QColor(self.textcolor))
        painter.drawText(rect, Qt.AlignmentFlag.AlignCenter,self.text)
        painter.end()

    def setColor(self, color):
        self.fillcolor = color
        self.update()

class QLedArray(QWidget):
    def __init__(self, posx = 100, posy = 100, radius = 100, color = 'white', ledcount = 16, parent = None):
        super(QLedArray, self).__init__(parent)
        self.posx = posx
        self.posy = posy
        self.radius = radius
        self.ledcount = ledcount
        self.color = color
        self.leds = []
        self.anglelist = []

        for i in range(self.ledcount):
            angle = 2*math.pi/self.ledcount * i - 0.5 * math.pi
            x = int(posx + radius * math.cos(angle))
            y = int(posy + radius * math.sin(angle))

            led = QLed(x, y, fillcolor=self.color, text=str(i+1))
            self.leds.append(led)
            self.anglelist.append(angle)
            led.setParent(self)

    def setColor(self, index, color):
        if index >= 0 and index < self.ledcount:
            self.leds[index].setColor(color)

class QArrow(QWidget):
    def __init__(self, posx, posy, angle = 0, length = 40, width = 5, headsize = 5,
                 edgecolor = 'red', fillcolor = 'red',
                 textcolor= 'black', text = 'arrow' ,fontsize = 15, parant = None):
        super(QArrow, self).__init__(parant)
        self.posx = posx
        self.posy = posy
        self.angle = angle
        self.length = length
        self.edgecolor = edgecolor
        self.fillcolor = fillcolor
        self.textcolor = textcolor
        self.text = text
        self.fontsize = fontsize
        self.headsize = headsize
        self.width = width

    def paintEvent(self,event):
        painter = QPainter()
        painter.begin(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        # Calculate arrow end point
        end_x = self.posx + (self.length - self.width) * math.cos(self.angle)
        end_y = self.posy + (self.length - self.width) * math.sin(self.angle)

        pen = QPen(QColor(self.edgecolor))
        pen.setWidthF(self.width)
        pen.setJoinStyle(Qt.PenJoinStyle.MiterJoin)
        painter.setPen(pen)
        painter.setBrush(QColor(self.fillcolor))
        painter.drawLine(int(self.posx), int(self.posy), int(end_x), int(end_y))

        # Calculate arrow head points, 150 and 210 are used to define the shape of arrow
        head_angle1 = self.angle + math.radians(150)  # 150 degrees back
        head_angle2 = self.angle + math.radians(210)  # 210 degrees back
        head_x1 = end_x + self.headsize * math.cos(head_angle1)
        head_y1 = end_y + self.headsize * math.sin(head_angle1)
        head_x2 = end_x + self.headsize * math.cos(head_angle2)
        head_y2 = end_y + self.headsize * math.sin(head_angle2)

        # Create arrow head polygon
        arrow_head = QPolygon([
            QPoint(int(end_x), int(end_y)),
            QPoint(int(head_x1), int(head_y1)),
            QPoint(int(head_x2), int(head_y2))
        ])

        painter.drawPolygon(arrow_head)
        painter.end()

    def setColor(self, color):
        self.fillcolor = color
        self.update()

    def setAngle(self, angle):
        self.angle = math.radians(angle)
        self.update()

    def setPosition(self, posx, posy):
        self.posx = posx
        self.posy = posy
        self.update()

class Indicator(QWidget):
    ROLE_COLORS = {
        'In1':  ('#E53935', '#FFFFFF', 'Inj + (Src)'),
        'In2':  ('#FB8C00', '#FFFFFF', 'Inj - (Snk)'),
        'Out1': ('#43A047', '#FFFFFF', 'Meas + (Pos)'),
        'Out2': ('#1E88E5', '#FFFFFF', 'Meas - (Neg)'),
    }

    def __init__(self, parent=None):
        super(Indicator, self).__init__(parent)
        self.boards = 4
        self.elec_per_board = 16
        self.active_roles = {
            'In1': None,
            'In2': None,
            'Out1': None,
            'Out2': None,
        }

    def setConfig(self, boards: int, elec_per_board: int):
        self.boards = max(1, int(boards))
        self.elec_per_board = max(1, int(elec_per_board))
        self.update()

    def setActiveElectrodes(self, inj_src, inj_snk, meas_pos, meas_neg):
        self.active_roles['In1'] = int(inj_src) if inj_src else None
        self.active_roles['In2'] = int(inj_snk) if inj_snk else None
        self.active_roles['Out1'] = int(meas_pos) if meas_pos else None
        self.active_roles['Out2'] = int(meas_neg) if meas_neg else None
        self.update()

    def clearActiveElectrodes(self):
        for k in self.active_roles:
            self.active_roles[k] = None
        self.update()

    def arrowVisible(self, a):
        if not a:
            self.clearActiveElectrodes()
        else:
            self.update()

    def setArrow(self, arrow, direction):
        if arrow in self.active_roles:
            self.active_roles[arrow] = int(direction) if direction else None
            self.update()

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)

        w = self.width()
        h = self.height()
        fg_color = self.palette().color(self.foregroundRole())

        # 1. Draw Legend at top
        legend_y = 6
        legend_h = 24
        role_keys = ['In1', 'In2', 'Out1', 'Out2']
        col_w = w / len(role_keys)
        legend_font = QFont("Segoe UI", 9, QFont.Weight.Bold)
        painter.setFont(legend_font)

        for idx, key in enumerate(role_keys):
            fill_hex, _, label = self.ROLE_COLORS[key]
            lx = int(idx * col_w + 6)
            ly = legend_y + 4
            painter.setPen(QPen(fg_color, 1))
            painter.setBrush(QColor(fill_hex))
            painter.drawEllipse(lx, ly, 14, 14)

            val = self.active_roles.get(key)
            val_str = f" ({val})" if val is not None else ""
            text_rect = QRect(lx + 18, legend_y, int(col_w - 22), legend_h)
            painter.setPen(fg_color)
            painter.drawText(text_rect, Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, label + val_str)

        # 2. Compute grid geometry
        top_margin = legend_y + legend_h + 22
        left_margin = 52
        right_margin = 8
        bottom_margin = 8

        avail_w = max(10, w - left_margin - right_margin)
        avail_h = max(10, h - top_margin - bottom_margin)

        rows = self.boards
        cols = self.elec_per_board

        cell_w = avail_w / cols
        cell_h = avail_h / rows
        diameter = max(8, min(cell_w * 0.84, cell_h * 0.78, 36))
        radius = diameter / 2.0

        # Map active electrodes to their role color
        elec_role = {}
        for key in role_keys:
            e_id = self.active_roles.get(key)
            if e_id is not None:
                elec_role[e_id] = key

        # Column headers (Channel X = 0 .. cols-1)
        hdr_font = QFont("Segoe UI", 7 if cols > 20 else 8)
        painter.setFont(hdr_font)
        painter.setPen(fg_color)
        for c in range(cols):
            cx = left_margin + (c + 0.5) * cell_w
            hdr_rect = QRect(int(cx - cell_w / 2), top_margin - 18, int(cell_w), 16)
            painter.drawText(hdr_rect, Qt.AlignmentFlag.AlignCenter, f"X{c}")

        # Row headers (Board 0 .. rows-1) and Electrode nodes
        row_font = QFont("Segoe UI", 8, QFont.Weight.Bold)
        num_font_size = 6 if diameter < 16 else (7 if diameter < 22 else 8)
        num_font = QFont("Segoe UI", num_font_size, QFont.Weight.Bold)

        for r in range(rows):
            cy = top_margin + (r + 0.5) * cell_h
            painter.setFont(row_font)
            painter.setPen(fg_color)
            row_rect = QRect(2, int(cy - cell_h / 2), left_margin - 6, int(cell_h))
            painter.drawText(row_rect, Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter, f"Board {r}")

            painter.setFont(num_font)
            for c in range(cols):
                cx = left_margin + (c + 0.5) * cell_w
                # Interleaved electrode ID matching hardware wiring:
                # board = (elec - 1) % boards, X = (elec - 1) // boards
                elec_id = c * rows + r + 1

                role_key = elec_role.get(elec_id)
                if role_key is not None:
                    fill_hex, _, _ = self.ROLE_COLORS[role_key]
                    fill_color = QColor(fill_hex)
                    border_pen = QPen(fg_color, 2.0)
                else:
                    fill_color = self.palette().color(self.backgroundRole())
                    border_pen = QPen(fg_color, 1.0)

                painter.setPen(border_pen)
                painter.setBrush(fill_color)
                painter.drawEllipse(
                    int(round(cx - radius)),
                    int(round(cy - radius)),
                    int(round(diameter)),
                    int(round(diameter))
                )

                painter.setPen(fg_color)
                node_rect = QRect(
                    int(round(cx - radius)),
                    int(round(cy - radius)),
                    int(round(diameter)),
                    int(round(diameter))
                )
                painter.drawText(node_rect, Qt.AlignmentFlag.AlignCenter, str(elec_id))

        painter.end()
