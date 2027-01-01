'''Starts the web interface of epic-mace. With a campaign database,
``epic-mace-gui campaign.db``, it is the campaign explorer, which compares
structures; see ``epic-mace-gui campaign.db --help``.

Without a database, ``epic-mace-gui [streamlit options]`` starts the page for
the generation of structures, e.g. ``epic-mace-gui --server.port 8502`` or, on a
remote machine, ``epic-mace-gui --server.headless true``. It is available from
this computer only; ``--server.address 0.0.0.0`` opens it to the network (it
has no login)'''

import os
import sys


def main():
    '''Starts the campaign explorer if a database is given, else Streamlit
    with the application and the given options'''
    if any(arg.endswith('.db') for arg in sys.argv[1:]):
        from ._server import main as explore
        return explore()
    try:
        from streamlit.web import cli as stcli
    except ImportError:
        print('The epic-mace GUI needs Streamlit and py3Dmol: '
              'pip install "epic-mace[gui]"', file = sys.stderr)
        sys.exit(1)
    app = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'app.py')
    extra = sys.argv[1:]
    # the application has no login: it is open to this computer only
    # unless another address is asked for
    if not any(arg.startswith('--server.address') for arg in extra):
        extra = ['--server.address', 'localhost'] + extra
    # no usage statistics are sent to Streamlit unless asked for
    if not any(arg.startswith('--browser.gatherUsageStats') for arg in extra):
        extra = ['--browser.gatherUsageStats', 'false'] + extra
    if not any(arg.startswith('--client.toolbarMode') for arg in extra):
        extra = ['--client.toolbarMode', 'minimal'] + extra
    sys.argv = ['streamlit', 'run', app] + extra
    sys.exit(stcli.main())


if __name__ == '__main__':
    main()
