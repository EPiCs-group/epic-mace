'''Local web server of the campaign explorer. It only reads the database, uses
the standard library alone and answers this computer only.'''

#%% Imports

import json
import os
import sys
import traceback
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlsplit

from ._campaign import Campaign, RequestError


#%% Constants

DefaultPort = 8600
_Static = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'static')
_Files = {'/': ('index.html', 'text/html; charset=utf-8'),
          '/app.js': ('app.js', 'text/javascript; charset=utf-8'),
          '/style.css': ('style.css', 'text/css; charset=utf-8'),
          '/3Dmol-min.js': ('3Dmol-min.js', 'text/javascript; charset=utf-8')}


#%% Server

class _Server(ThreadingHTTPServer):

    # on Windows this option would let a second server take a port that is in
    # use, and the browser would show the database of the first one
    allow_reuse_address = os.name != 'nt'


class _Handler(BaseHTTPRequestHandler):

    server_version = 'epic-mace'

    def log_message(self, *args):
        pass

    def _Send(self, code, body, content_type):
        self.send_response(code)
        self.send_header('Content-Type', content_type)
        self.send_header('Content-Length', str(len(body)))
        self.send_header('Cache-Control', 'no-cache')
        self.send_header('X-Content-Type-Options', 'nosniff')
        self.end_headers()
        self.wfile.write(body)

    def _SendJSON(self, code, data):
        self._Send(code, json.dumps(data).encode('utf-8'), 'application/json')

    def do_GET(self):
        # a foreign web page that points its own name to 127.0.0.1 must not
        # be able to read the data
        host = self.headers.get('Host', '').rsplit(':', 1)[0]
        if host not in ('localhost', '127.0.0.1'):
            return self._SendJSON(403, {'error': 'Open the page as http://localhost'})
        url = urlsplit(self.path)
        try:
            if url.path in _Files:
                name, content_type = _Files[url.path]
                with open(os.path.join(_Static, name), 'rb') as inpf:
                    return self._Send(200, inpf.read(), content_type)
            query = {key: vals[-1] for key, vals in parse_qs(url.query).items()}
            campaign = self.server.campaign
            if url.path == '/api/version':
                data = {'version': campaign.Version()}
            elif url.path == '/api/overview':
                data = campaign.Overview()
            elif url.path == '/api/system':
                data = campaign.System(query.get('name', ''))
            elif url.path == '/api/compare':
                try:
                    ids = [int(idx) for idx in query.get('ids', '').split(',')]
                    frame = int(query['frame']) if query.get('frame') else None
                except ValueError:
                    raise RequestError('Bad list of structures')
                fit = query.get('fit', 'molecule')
                try:
                    # 12:0.6.8,15:0.6.9 for atoms of the structures 12 and 15
                    atoms = {int(idx): [int(i) for i in text.split('.')] for idx, text in
                             (item.split(':') for item in query.get('atoms', '').split(',') if item)}
                except ValueError:
                    raise RequestError('Bad list of atoms')
                if fit not in ('molecule', 'sphere', 'part', 'atoms'):
                    raise RequestError(f'Bad fit: {fit}')
                data = campaign.Compare(ids, fit, query.get('mirror') == '1', frame, atoms)
            else:
                return self._SendJSON(404, {'error': 'Not found'})
            self._SendJSON(200, data)
        except RequestError as e:
            self._SendJSON(400, {'error': str(e)})
        except (BrokenPipeError, ConnectionResetError):
            pass
        except Exception as e:
            traceback.print_exc()
            self._SendJSON(500, {'error': f'{type(e).__name__}: {e}'})


def MakeServer(path, port = DefaultPort):
    '''Server for a database; if the port is taken, one of the next ones is
    used

    Arguments:
        path (str): path of the database
        port (int): port; 0 for any free one

    Returns:
        ThreadingHTTPServer: call its serve_forever()
    '''
    campaign = Campaign(path)
    for shift in range(20):
        try:
            server = _Server(('127.0.0.1', port + shift), _Handler)
            break
        except OSError:
            if port == 0 or shift == 19:
                raise
    server.daemon_threads = True
    server.campaign = campaign
    return server


def main(argv = None):
    '''Opens the campaign explorer in the browser'''
    import argparse
    parser = argparse.ArgumentParser(
        prog = 'epic-mace-gui', description = 'Compares the structures of a campaign database '
        'in the browser. The database is not changed. The page is available from this computer '
        'only; for a remote machine, use an ssh tunnel (ssh -L 8600:localhost:8600 ...).')
    parser.add_argument('db', help = 'database (.db) made with epic-mace --db')
    parser.add_argument('--port', type = int, default = DefaultPort,
                        help = 'port (default: %(default)s, or the next free one)')
    parser.add_argument('--no-browser', action = 'store_true', help = 'do not open the browser')
    args = parser.parse_args(argv)
    try:
        server = MakeServer(args.db, args.port)
    except (ImportError, ValueError, OSError) as e:
        print(f'Error: {e}', file = sys.stderr)
        sys.exit(1)
    url = f'http://localhost:{server.server_address[1]}'
    print(f'{args.db}: {url} (Ctrl-C to stop)', flush = True)
    if not args.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
