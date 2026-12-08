


from PyQt6.QtCore import QObject, pyqtSignal
from PyQt6.QtNetwork import QTcpServer, QHostAddress
import struct


class Qtcp(QObject):

    sig = pyqtSignal(int,str,str)
    sig_client_ready = pyqtSignal()

    def __init__(self,port = 5000, parent = None):
        super(Qtcp, self).__init__(parent)

        self.port = port

        self.Server = QTcpServer(self)
        self.Server.newConnection.connect(self.on_new_connection)
        self.Server.connectionCnt = 0

        self.clients = []

        self.connectioncnt = 0

        self.HDR = b'@$'
        self.TRM = b'*#'

        self.response_cnt = 0


    def communication_init(self):
        self.Server.listen(QHostAddress.SpecialAddress.Any, self.port)
        if self.Server.isListening():
            self.log(f'✅ TCP Server listening on 127.0.0.1:{self.port}')
            self.setLedColor(1, "green", f"127.0.0.1:{self.port}")

    def communication_deinit(self):
        self.Server.close()
        self.setLedColor(1, "red")
        self.log('TCP Server has been closed')

    def on_new_connection(self):
        client_socket = self.Server.nextPendingConnection()
        client_socket.readyRead.connect(lambda: self.read_from_client(client_socket))
        client_socket.disconnected.connect(lambda: self.client_disconnected(client_socket))
        addr = client_socket.peerAddress().toString()
        portnum = client_socket.peerPort()
        self.clients.append(client_socket)
        self.log("🔌 Client connected")
        self.connectioncnt += 1
        self.setLedColor(self.connectioncnt+1, "green", f"{addr}:{portnum}")

    def client_disconnected(self, client_socket):
        self.clients.remove(client_socket)
        client_socket.deleteLater()
        self.log("❌ Client disconnected")

    def read_from_client(self, client_socket):
        data = client_socket.readAll()
        self.response_cnt += 1
        self.log(f"📩 Client done: {self.response_cnt}")

        if self.response_cnt == 2:
            self.sig_client_ready.emit()
            self.response_cnt = 0

    def send_to_all_clients(self,message):
        #message = "\xff\xfe\xfd"
        self.response_cnt = 0

        for client in self.clients:
            if client.state() == client.SocketState.ConnectedState:
                client.write(message)
                client.flush()
        self.log(f"📤 Sent to clients: {message}")

    def makepacket(self,motor1_pos: int,
                        motor2_pos: int,
                        relay_states):

        r1 = 0  # bits 0-31
        r2 = 0  # bits 32-63
        for i, state in enumerate(relay_states):
            if i >= 64:
                break
            if state:
                if i < 32:
                    r1 |= (1 << i)
                else:
                    r2 |= (1 << (i - 32))

        payload = struct.pack("<hhII", motor1_pos, motor2_pos, r1, r2)
        packet = self.HDR + payload + self.TRM
        print(packet)

        return packet

    def resetSystem(self):
        packet = self.makepacket(0,0,[0]*64)
        self.send_to_all_clients(packet)

    def sendpacket(self,motor1_pos: int,
                        motor2_pos: int,
                        relay_states):
        packet = self.makepacket(motor1_pos,motor2_pos,relay_states)
        self.send_to_all_clients(packet)

    def log(self, msg):
        self.sig.emit(0," ",msg)

    def setLedColor(self, ledid, color, msg = " "):
        self.sig.emit(ledid,color,msg)


