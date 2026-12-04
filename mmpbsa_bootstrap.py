import ctypes, os, platform, shutil, subprocess, sys, tarfile, urllib.request

ENV_REL = '.md_analysis_suite/mamba/envs/mmpbsa'
BIN_REL = '.md_analysis_suite/bin/micromamba'

def _plat_tag():
    m = platform.machine().lower()
    if sys.platform.startswith('linux'):
        return 'linux-aarch64' if m in ('aarch64', 'arm64') else 'linux-64'
    if sys.platform == 'darwin':
        return 'osx-arm64' if m in ('arm64', 'aarch64') else 'osx-64'
    return 'linux-64'

def ensure_wsl2(log=print):
    try:
        r = subprocess.run(['wsl.exe', '-l', '-q'], capture_output=True, timeout=15)
        raw = r.stdout.replace(b'\x00', b'').decode('utf-8', errors='ignore')
        distros = [d.strip() for d in raw.splitlines() if d.strip() and 'docker-desktop' not in d.lower()]
        if r.returncode == 0 and distros:
            log(f'[OK] WSL2 detected (distro: {distros[0]}).')
            return True
    except Exception:
        pass
    log('[INFO] WSL2 / Ubuntu not found. Requesting Administrator permission to install WSL2 + Ubuntu...')
    try:
        ctypes.windll.shell32.ShellExecuteW(None, 'runas', 'powershell.exe', '-NoExit -Command wsl --install -d Ubuntu', None, 1)
        log('[ACTION REQUIRED] Complete the WSL2 Ubuntu setup in the elevated PowerShell window, reboot Windows once if prompted, then click [Setup MM-PBSA Engine] again.')
    except Exception as e:
        log(f'[ERROR] Could not launch WSL2 installer automatically: {e}')
    return False

def install_mmpbsa_engine(log=print):
    if sys.platform == 'win32':
        if not ensure_wsl2(log):
            return False
        sh = (
            'set -e; '
            'if command -v gmx_MMPBSA >/dev/null 2>\x261 || [ -x \x24HOME/.md_analysis_suite/mamba/envs/mmpbsa/bin/gmx_MMPBSA ]; then '
            'echo [OK]_gmx_MMPBSA_already_installed_inside_WSL2; exit 0; fi; '
            'mkdir -p \x24HOME/.md_analysis_suite/bin \x24HOME/.md_analysis_suite/mamba; '
            'if [ ! -x \x24HOME/.md_analysis_suite/bin/micromamba ]; then '
            'echo [1/2]_Downloading_Micromamba_inside_WSL2...; '
            'curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj -C \x24HOME/.md_analysis_suite bin/micromamba; fi; '
            'echo [2/2]_Installing_gmx_MMPBSA_and_GROMACS_3_to_6_min...; '
            '\x24HOME/.md_analysis_suite/bin/micromamba create -y -r \x24HOME/.md_analysis_suite/mamba -p \x24HOME/.md_analysis_suite/mamba/envs/mmpbsa -c conda-forge gmx_mmpbsa gromacs; '
            'echo [DONE]_MM-PBSA_and_GROMACS_ready_inside_WSL2'
        )
        p = subprocess.Popen(['wsl.exe', 'bash', '-lc', sh], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for line in p.stdout:
            log(line.rstrip())
        p.wait()
        return p.returncode == 0
    home = os.path.expanduser('~')
    env_dir = os.path.join(home, ENV_REL)
    mm_bin = os.path.join(home, BIN_REL)
    if shutil.which('gmx_MMPBSA') or os.path.isfile(os.path.join(env_dir, 'bin', 'gmx_MMPBSA')):
        log('[OK] gmx_MMPBSA is already installed.')
        return True
    os.makedirs(os.path.dirname(mm_bin), exist_ok=True)
    if not os.path.isfile(mm_bin):
        tag = _plat_tag()
        url = f'https://micro.mamba.pm/api/micromamba/{tag}/latest'
        log(f'[1/2] Downloading Micromamba ({tag})...')
        tgz = mm_bin + '.tar.bz2'
        urllib.request.urlretrieve(url, tgz)
        with tarfile.open(tgz, 'r:bz2') as tf:
            member = [m for m in tf.getmembers() if m.name.endswith('bin/micromamba')][0]
            with tf.extractfile(member) as src, open(mm_bin, 'wb') as dst:
                dst.write(src.read())
        os.chmod(mm_bin, 0o755)
        os.remove(tgz)
    log('[2/2] Installing gmx_MMPBSA + GROMACS from conda-forge (3-6 min)...')
    cmd = [mm_bin, 'create', '-y', '-r', os.path.join(home, '.md_analysis_suite/mamba'), '-p', env_dir, '-c', 'conda-forge', 'gmx_mmpbsa', 'gromacs']
    env = os.environ.copy()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    for line in p.stdout:
        log(line.rstrip())
    p.wait()
    if p.returncode != 0 and sys.platform == 'darwin' and platform.machine().lower() in ('arm64', 'aarch64'):
        log('[INFO] Retrying macOS installation with Rosetta x86_64 subdir...')
        env['CONDA_SUBDIR'] = 'osx-64'
        p2 = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
        for line in p2.stdout:
            log(line.rstrip())
        p2.wait()
        return p2.returncode == 0
    return p.returncode == 0
