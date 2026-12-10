#!/usr/bin/env python3
"""remote.py - send work from this Mac to the compute nodes on the local network (docs/compute-nodes.md).

A node is a machine reachable by SSH with a key, where the engine is built and jobs run detached with their logs.
Machines and logins are kept out of the repository, in ~/.openphysicsai/nodes.json:

    {"bignode": {"host": "192.0.2.20", "mdns": "<name>.local", "user": "...", "key": "~/.ssh/openphysics_node",
                 "kind": "windows-wsl", "distro": "Ubuntu-24.04", "repo": "/home/node/openphysics", "threads": 8}}

kind "windows-wsl": Windows' own OpenSSH server (PowerShell as its shell) in front of Linux in WSL2; commands go to
Linux on stdin, files through rsync inside WSL, and a keep-alive process started outside any SSH session keeps the
distribution running between connections. kind "linux": a plain Linux machine.

    python3 tools/remote.py status [NODE]          reachable, Linux running, load, memory, jobs
    python3 tools/remote.py wake [NODE]            start the keep-alive if it is not running
    python3 tools/remote.py sync [NODE] [--untracked] [--to DIR]  the repository's tracked files (no website, no gallery
                                                   media); --untracked: also its new files git does not ignore; --to: a
                                                   folder of this session's own on the node instead of the copy
    python3 tools/remote.py build|run ... --in DIR in that folder
    python3 tools/remote.py put [NODE] FILE... --to DIR   files a job needs that the repository does not track
    python3 tools/remote.py build [NODE] [TARGET]  make -jN TARGET in the node's copy (headless by default)
    python3 tools/remote.py run [NODE] [--name N] -- COMMAND...   a detached job in the node's copy; prints its id
    python3 tools/remote.py jobs [NODE]            every job: state, exit code, seconds, command
    python3 tools/remote.py log [NODE] JOB [--lines N]
    python3 tools/remote.py fetch [NODE] JOB PATH...   copy files from the node's copy (or an absolute path) to build/remote/NODE/JOB/
    python3 tools/remote.py sh [NODE] -- COMMAND...    a short command in the node's copy, in the foreground

NODE may be left out when only one node is configured.

Lanes keep separate work apart on a shared node. A lane is one place on the node, ~/lanes/LANE/ beside the shared
copy, with its own copy of the sources, its own build, its own jobs and its own scratch (TMPDIR). A checkout on the Mac
is given its lane once, and every command from it then works there; the other lanes' jobs are counted, not shown.

    python3 tools/remote.py lane NAME              this checkout works in lane NAME (kept in its own git directory)
    python3 tools/remote.py lane [--clear]         show this checkout's lane, or go back to the node's shared copy
    python3 tools/remote.py --lane NAME COMMAND... one command in lane NAME
    python3 tools/remote.py --checkout DIR COMMAND...  work from another checkout (its files, its lane), as if run there

Without a lane, the commands use the node's shared copy, as before.
"""
import json
import os
import pathlib
import shlex
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
CONFIG = pathlib.Path.home() / ".openphysicsai" / "nodes.json"
NOISE = "Failed to start the systemd user session"  # WSL's message when the per-user manager does not start; harmless
LANE_FILE = "openphysics-lane"  # in the checkout's own git directory (each worktree has one), never committed


def load_nodes(planned=False):
    """the configured nodes; an entry with "planned": true is a machine not set up yet, left out unless asked for"""
    if not CONFIG.exists():
        sys.exit("remote.py: no nodes configured (%s); see docs/compute-nodes.md" % CONFIG)
    return {k: v for k, v in json.loads(CONFIG.read_text()).items() if planned or not v.get("planned")}


def pick(nodes, args):
    if args and args[0] in nodes:
        return args[0], nodes[args[0]], args[1:]
    if len(nodes) == 1:
        name = next(iter(nodes))
        return name, nodes[name], args
    sys.exit("remote.py: name the node, one of: %s" % ", ".join(nodes))


def lane_file():
    r = subprocess.run(["git", "rev-parse", "--absolute-git-dir"], cwd=ROOT, text=True, capture_output=True)
    return pathlib.Path(r.stdout.strip()) / LANE_FILE if r.returncode == 0 and r.stdout.strip() else None


def valid_lane(name):
    if not (name and len(name) <= 40 and name[0].isalnum() and all(c.isalnum() or c in "-_" for c in name)):
        sys.exit("remote.py: a lane is named with letters, digits, - and _ (at most 40, the first a letter or digit): %r" % name)
    return name


def checkout_lane():
    p = lane_file()
    return valid_lane(p.read_text().strip()) if p and p.exists() else None


def place(n, lane):
    """the node's places for a lane: its copy, jobs, build log and scratch, beside the shared copy; lane None is the
    shared copy itself, with its jobs in ~/jobs as before"""
    n = dict(n, lane=lane, home=str(pathlib.PurePosixPath(n["repo"]).parent))
    if lane:
        root = "%s/lanes/%s" % (n["home"], lane)
        n.update(lane_root=root, repo=root + "/repo", jobs=root + "/jobs", buildlog=root + "/build.log", tmp=root + "/tmp")
    else:
        n.update(lane_root=None, jobs="~/jobs", buildlog="~/build.log", tmp=None)
    return n


def where(n):
    return "lane %s" % n["lane"] if n["lane"] else "the shared copy"


def q(path):
    """a node path for bash: ~/ stays unquoted so that it expands"""
    return path if path.startswith("~/") else shlex.quote(path)


def ssh_base(n):
    key = os.path.expanduser(n.get("key", "~/.ssh/openphysics_node"))
    # IPv4 only: by its name, ssh would try the node's IPv6 link-local address first, and Windows' sshd refuses the
    # key there ("Permission denied (publickey)"), which left a node offline after it moved between Wi-Fi and cable
    return ["ssh", "-i", key, "-o", "IdentitiesOnly=yes", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10",
            "-o", "ServerAliveInterval=30", "-o", "AddressFamily=inet", "%s@%s" % (n["user"], n["host"])]


def clean(text):
    return "\n".join(l for l in text.replace("\r", "").replace("\0", "").splitlines() if NOISE not in l and l.strip())


def linux(n, script, check=True, capture=True, root=False):
    """a bash script run in the node's Linux, sent on stdin (no quoting through Windows' shells); root=True runs it
    as root there (WSL's own -u root; on a plain Linux node, sudo without a password)"""
    if n["kind"] == "windows-wsl":
        cmd = ssh_base(n) + ["wsl.exe -d %s%s -- bash -s" % (n["distro"], " -u root" if root else "")]
    else:
        cmd = ssh_base(n) + ["sudo -n bash -s" if root else "bash -s"]
    r = subprocess.run(cmd, input=script, text=True, capture_output=capture)
    if capture:
        out = clean(r.stdout + ("\n" + r.stderr if r.returncode else ""))
        if check and r.returncode:
            sys.exit("remote.py: the node answered with exit %d:\n%s" % (r.returncode, out))
        return out
    return ""


def windows(n, command):
    """a PowerShell command on a windows-wsl node"""
    r = subprocess.run(ssh_base(n) + [command], text=True, capture_output=True)
    return r.returncode, clean(r.stdout + r.stderr)


def reachable(n):
    r = subprocess.run(["nc", "-z", "-G", "3", n["host"], "22"], capture_output=True)
    if r.returncode and n.get("mdns"):  # the address may have changed (Wi-Fi <-> cable): ask for the machine by name
        r2 = subprocess.run(["nc", "-4", "-z", "-G", "3", n["mdns"], "22"], capture_output=True)
        if r2.returncode == 0:
            print("note: %s now answers at %s, not %s; update %s" % (n["mdns"], n["mdns"], n["host"], CONFIG))
            n["host"] = n["mdns"]
            return True
    return r.returncode == 0


KEEPALIVE = "sleep infinity"


def keepalive_running(n):
    code, out = windows(n, "(Get-CimInstance Win32_Process | Where-Object { $_.Name -eq 'wsl.exe' -and $_.CommandLine -like '*%s*' } "
                           "| Measure-Object).Count" % KEEPALIVE)
    return code == 0 and out.strip().isdigit() and int(out.strip()) > 0


def wake(n):
    if n["kind"] != "windows-wsl":
        return "a plain Linux node needs no keep-alive"
    if keepalive_running(n):
        return "keep-alive already running"
    code, out = windows(n, "$r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{ CommandLine = "
                           "'C:\\Windows\\System32\\wsl.exe -d %s --exec /usr/bin/%s' }; $r.ReturnValue" % (n["distro"], KEEPALIVE))
    return "keep-alive started" if code == 0 and out.strip().endswith("0") else "keep-alive could not start: %s" % out


def cmd_status(name, n, args):
    if not reachable(n):
        sys.exit("%s: not reachable on port 22 (%s); is it on and on this network?" % (name, n["host"]))
    print("%s: reachable at %s" % (name, n["host"]))
    if n["kind"] == "windows-wsl":
        code, out = windows(n, "$env:WSL_UTF8=1; (wsl.exe -l -v | Select-String '%s').ToString().Trim()" % n["distro"])
        print("  linux: %s" % (out or "?"))
        print("  keep-alive: %s" % ("running" if keepalive_running(n) else "NOT running (python3 tools/remote.py wake)"))
    print(linux(n, r'''
echo "  load: $(cut -d' ' -f1-3 /proc/loadavg) on $(nproc) threads; memory free $(free -g | awk '/Mem:/{print $7}') of $(free -g | awk '/Mem:/{print $2}') GB; disk free $(df -h ~ | awk 'NR==2{print $4}')"
count() { n=0; r=0; for d in "$2"/*/; do [ -d "$d" ] || continue; n=$((n+1)); [ "$(cat "$d/state" 2>/dev/null)" = running ] && r=$((r+1)); done; echo "  $1: $n jobs, running $r"; }
count "shared copy" ~/jobs
for l in %s/lanes/*/; do [ -d "$l" ] || continue; count "lane $(basename "$l")" "$l/jobs"; done; true
''' % shlex.quote(n["home"])))
    print("  this command works in %s" % where(n))


def cmd_wake(name, n, args):
    print("%s: %s" % (name, wake(n)))


def own_folder(n, args, flag):
    """--to DIR / --in DIR: a session's own copy on the node (its branch beside the shared copy, which other sessions
    use); returns the folder and the remaining arguments"""
    if flag in args:
        i = args.index(flag)
        if i + 1 < len(args):
            return args[i + 1], args[:i] + args[i + 2:]
    return n["repo"], args


def cmd_sync(name, n, args):
    dest, args = own_folder(n, args, "--to")
    if dest != n["repo"]:
        linux(n, "mkdir -p %s" % dest)
    files = subprocess.run(["git", "ls-files"], cwd=ROOT, text=True, capture_output=True, check=True).stdout.splitlines()
    if "--untracked" in args:   # also the checkout's new files that git does not ignore (work not yet committed)
        files += subprocess.run(["git", "ls-files", "--others", "--exclude-standard"], cwd=ROOT, text=True,
                                capture_output=True, check=True).stdout.splitlines()
    keep = [f for f in files if not f.startswith(("docs/images/", "docs/media/", "site/"))]
    lst = ROOT / "build" / "remote-sync-files.txt"
    lst.parent.mkdir(exist_ok=True)
    lst.write_text("\n".join(keep) + "\n")
    if n["lane"]:  # the lane's places, and a note of which branch it holds
        branch = subprocess.run(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=ROOT, text=True, capture_output=True).stdout.strip()
        linux(n, 'r=%s; mkdir -p "$r/repo" "$r/jobs" "$r/tmp" && printf "lane %%s\\nbranch %%s\\nsynced %%s\\n" %s %s "$(date -Is)" > "$r/ABOUT"'
                 % (shlex.quote(n["lane_root"]), shlex.quote(n["lane"]), shlex.quote(branch or "?")))
    rsh = " ".join(shlex.quote(a) for a in ssh_base(n)[:-1])
    cmd = ["rsync", "-az", "--files-from=%s" % lst, "-e", rsh]
    if n["kind"] == "windows-wsl":
        cmd += ["--rsync-path=wsl -d %s rsync" % n["distro"]]
    cmd += ["./", "%s@%s:%s/" % (n["user"], n["host"], dest)]
    r = subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True)
    lst.unlink()
    if r.returncode:
        sys.exit("remote.py: rsync failed (%d): %s" % (r.returncode, clean(r.stderr)))
    print("%s: %d files in sync with %s (%s)" % (name, len(keep), dest, where(n) if dest == n["repo"] else "a folder of its own"))


def cmd_put(name, n, args):
    """files of this Mac (inputs a job needs that the repository does not track) into a folder of the node"""
    dest, files = own_folder(n, args, "--to")
    if dest == n["repo"] or not files:
        sys.exit("remote.py put: give the files and --to DIR (an absolute folder on the node)")
    linux(n, "mkdir -p %s" % shlex.quote(dest))
    rsh = " ".join(shlex.quote(a) for a in ssh_base(n)[:-1])
    cmd = ["rsync", "-az", "-e", rsh]
    if n["kind"] == "windows-wsl":
        cmd += ["--rsync-path=wsl -d %s rsync" % n["distro"]]
    cmd += [str(pathlib.Path(f).resolve()) for f in files] + ["%s@%s:%s/" % (n["user"], n["host"], dest)]
    r = subprocess.run(cmd, text=True, capture_output=True)
    if r.returncode:
        sys.exit("remote.py: rsync failed (%d): %s" % (r.returncode, clean(r.stderr)))
    print("%s: %d files into %s" % (name, len(files), dest))


def cmd_build(name, n, args):
    folder, args = own_folder(n, args, "--in")
    target = " ".join(shlex.quote(a) for a in args) or "headless"
    print(linux(n, 'cd %s && start=$(date +%%s) && make -j%d %s > %s 2>&1; c=$?; echo "make %s in %s: exit $c in $(( $(date +%%s) - start )) s"; '
                   '[ $c -eq 0 ] || tail -15 %s' % (q(folder), n.get("threads", 4), target, q(n["buildlog"]), target,
                                                   where(n) if folder == n["repo"] else folder, q(n["buildlog"])), check=False))


def cmd_run(name, n, args):
    folder, args = own_folder(n, args, "--in")
    label = "job"
    if args[:1] == ["--name"] and len(args) > 2:
        label, args = args[1], args[2:]
    if args[:1] == ["--"]:
        args = args[1:]
    if not args:
        sys.exit("remote.py run: give the command after --")
    if n["kind"] == "windows-wsl" and not keepalive_running(n):
        print(wake(n))
    command = " ".join(args) if len(args) == 1 else " ".join(shlex.quote(a) for a in args)
    script = r'''
set -e
id=$(date +%%Y%%m%%d-%%H%%M%%S)-%(label)s
d=%(jobs)s/$id; mkdir -p "$d"
cat > "$d/cmd" <<'OPENPHYSICS_CMD'
cd %(repo)s%(scratch)s
%(command)s
OPENPHYSICS_CMD
date -Is > "$d/started"; echo running > "$d/state"
D="$d" nohup setsid bash -c 'echo $$ > "$D/pid"; start=$(date +%%s); bash "$D/cmd" > "$D/log" 2>&1; code=$?; echo $code > "$D/exit"; echo $(( $(date +%%s) - start )) > "$D/seconds"; echo done > "$D/state"' > /dev/null 2>&1 < /dev/null &
# WSL ends what has not detached when the connection closes: wait until the job has written its pid
for i in $(seq 1 100); do [ -s "$d/pid" ] && break; sleep 0.1; done
[ -s "$d/pid" ] || { echo "the job did not start" >&2; echo failed > "$d/state"; exit 1; }
echo "$id"
''' % {"label": "".join(c for c in label if c.isalnum() or c in "-_") or "job", "repo": q(folder), "command": command,
       "jobs": q(n["jobs"]), "scratch": '; export TMPDIR=%s; mkdir -p "$TMPDIR"' % shlex.quote(n["tmp"]) if n["tmp"] else ""}
    job = linux(n, script).strip().splitlines()[-1]
    print("%s: started %s in %s" % (name, job, where(n)))
    print("  follow it: python3 tools/remote.py log %s %s" % (name, job))


def cmd_jobs(name, n, args):
    print(linux(n, r'''
for d in JOBS/*/; do [ -d "$d" ] || continue
  id=$(basename "$d"); st=$(cat "$d/state" 2>/dev/null); ex=$(cat "$d/exit" 2>/dev/null); s=$(cat "$d/seconds" 2>/dev/null)
  printf "%-36s %-8s exit %-4s %6s s  %s\n" "$id" "$st" "${ex:--}" "${s:--}" "$(sed -n 2p "$d/cmd" | cut -c1-70)"
done
'''.replace("JOBS", q(n["jobs"]))) or "%s: no jobs yet in %s" % (name, where(n)))


def cmd_log(name, n, args):
    lines = 40
    if "--lines" in args:
        i = args.index("--lines")
        lines = int(args[i + 1])
        args = args[:i] + args[i + 2:]
    if not args:
        sys.exit("remote.py log: give the job id")
    print(linux(n, 'd=%s/%s; echo "state: $(cat $d/state) exit: $(cat $d/exit 2>/dev/null || echo -)"; tail -n %d "$d/log"' % (q(n["jobs"]), shlex.quote(args[0]), lines), check=False))


def cmd_fetch(name, n, args):
    if len(args) < 2:
        sys.exit("remote.py fetch: give the job id and one or more paths inside the node's copy")
    job, paths = args[0], args[1:]
    dest = fetch_dir(name, job, n["lane"])
    dest.mkdir(parents=True, exist_ok=True)
    rsh = " ".join(shlex.quote(a) for a in ssh_base(n)[:-1])
    for p in paths:
        cmd = ["rsync", "-az", "-e", rsh]
        if n["kind"] == "windows-wsl":
            cmd += ["--rsync-path=wsl -d %s rsync" % n["distro"]]
        src = p if p.startswith(("/", "~")) else "%s/%s" % (n["repo"], p)  # an absolute path: a session's own folder
        cmd += ["%s@%s:%s" % (n["user"], n["host"], src), str(dest) + "/"]
        r = subprocess.run(cmd, text=True, capture_output=True)
        print("%s %s -> %s" % ("fetched" if r.returncode == 0 else "FAILED", p, dest) + ("" if r.returncode == 0 else ": " + clean(r.stderr)))


def fetch_dir(name, job, lane=False):
    """where fetch puts a job's files on this Mac: build/remote/NODE[/LANE]/JOB; lane False means this checkout's own
    lane, so that a tool calling remote.py finds what it fetched"""
    if lane is False:
        lane = checkout_lane()
    return ROOT / "build" / "remote" / name / (lane or "") / job


def cmd_sh(name, n, args):
    if args[:1] == ["--"]:
        args = args[1:]
    command = " ".join(args) if len(args) == 1 else " ".join(shlex.quote(a) for a in args)
    scratch = "export TMPDIR=%s && " % shlex.quote(n["tmp"]) if n["tmp"] else ""
    print(linux(n, "cd %s && %s%s" % (shlex.quote(n["repo"]), scratch, command), check=False))


def cmd_lane(args):
    p = lane_file()
    if p is None:
        sys.exit("remote.py lane: %s is not a git checkout" % ROOT)
    if args[:1] == ["--clear"]:
        if p.exists():
            p.unlink()
        print("this checkout now works in the node's shared copy")
    elif args:
        p.write_text(valid_lane(args[0]) + "\n")
        print("this checkout now works in lane %s: its own copy, build, jobs and scratch in ~/lanes/%s on the node" % (args[0], args[0]))
    else:
        lane = checkout_lane()
        print("this checkout works in %s" % ("lane %s (~/lanes/%s on the node)" % (lane, lane) if lane else "the node's shared copy"))


COMMANDS = {"status": cmd_status, "wake": cmd_wake, "sync": cmd_sync, "put": cmd_put, "build": cmd_build, "run": cmd_run, "jobs": cmd_jobs,
            "log": cmd_log, "fetch": cmd_fetch, "sh": cmd_sh}


def option(argv, flag):
    """take `flag VALUE` from before the command's own arguments (`--`)"""
    head = argv[:argv.index("--")] if "--" in argv else argv
    if flag not in head:
        return None
    i = head.index(flag)
    if i + 1 >= len(head):
        sys.exit("remote.py: %s needs a value" % flag)
    value = argv[i + 1]
    del argv[i:i + 2]
    return value


def main():
    global ROOT
    argv = sys.argv[1:]
    lane = option(argv, "--lane")
    lane = valid_lane(lane) if lane else None
    checkout = option(argv, "--checkout")  # work from another checkout (a worktree without this tool): its files, its lane
    if checkout:
        top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=os.path.expanduser(checkout), text=True, capture_output=True)
        if top.returncode:
            sys.exit("remote.py: --checkout %s is not a git checkout" % checkout)
        ROOT = pathlib.Path(top.stdout.strip())
    if argv[:1] == ["lane"]:
        cmd_lane(argv[1:])
        return 0
    if not argv or argv[0] not in COMMANDS:
        print(__doc__)
        return 2
    nodes = load_nodes()
    name, n, rest = pick(nodes, argv[1:])
    COMMANDS[argv[0]](name, place(n, lane or checkout_lane()), rest)
    return 0


if __name__ == "__main__":
    sys.exit(main())
