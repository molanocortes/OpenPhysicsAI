#!/bin/sh
# install.sh - installs openphysics-queue as a LaunchAgent of this user (docs/queue.md). For the owner to run: it writes
# ~/Library/LaunchAgents and starts a daemon, so no session runs it on its own.
#
#   make openphysics-queue openphysics-ctl && tools/queue/install.sh [--dry-run]
#
# It copies the built openphysics-queue to <state>/bin/openphysics-queue (a rebuild or a moved checkout then leaves the
# running daemon and its supervisors alone), writes ~/Library/LaunchAgents/com.openphysicsai.queue.plist from the
# template beside this script, checks it with plutil and loads it with launchctl. Run again, it replaces the daemon; the
# jobs running meanwhile live on under their supervisors and are re-adopted. The state directory is
# $OPENPHYSICS_QUEUE_STATE (or the older $NAVIER_QUEUE_STATE) or ~/.openphysicsai/queue. --dry-run prints the property
# list and the commands, and changes nothing.
set -eu
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
SRC=${OPENPHYSICS_QUEUE_BIN:-${NAVIER_QUEUE_BIN:-$ROOT/openphysics-queue}}
STATE=${OPENPHYSICS_QUEUE_STATE:-${NAVIER_QUEUE_STATE:-$HOME/.openphysicsai/queue}}
LABEL=com.openphysicsai.queue
PLIST=$HOME/Library/LaunchAgents/$LABEL.plist
DEST=$STATE/bin/openphysics-queue
DOMAIN=gui/$(id -u)
DRY=0
[ "${1:-}" = "--dry-run" ] && DRY=1

if [ ! -x "$SRC" ]; then
    echo "install.sh: $SRC is not built: make openphysics-queue openphysics-ctl" >&2
    exit 1
fi
case "$STATE$DEST$PATH" in
*'&'* | *'<'* | *'>'* | *'|'*)
    echo "install.sh: the state directory or PATH holds a character the property list cannot carry (& < > |)" >&2
    exit 1
    ;;
esac

render() {
    sed -e "s|@OPENPHYSICS_QUEUE@|$DEST|g" -e "s|@STATE_DIR@|$STATE|g" -e "s|@PATH@|$PATH|g" "$ROOT/tools/queue/$LABEL.plist"
}

if [ $DRY -eq 1 ]; then
    echo "# would copy $SRC to $DEST and write $PLIST:"
    render
    echo "# then: launchctl bootout $DOMAIN/$LABEL (if loaded); launchctl bootstrap $DOMAIN $PLIST"
    exit 0
fi

mkdir -p "$STATE/bin" "$HOME/Library/LaunchAgents"
chmod 700 "$STATE"
cp "$SRC" "$DEST.new"
mv "$DEST.new" "$DEST"
render > "$PLIST.new"
plutil -lint "$PLIST.new" >/dev/null
if launchctl print "$DOMAIN/$LABEL" >/dev/null 2>&1; then
    launchctl bootout "$DOMAIN/$LABEL" || true
    sleep 1
fi
mv "$PLIST.new" "$PLIST"
launchctl bootstrap "$DOMAIN" "$PLIST"

i=0
while [ $i -lt 50 ]; do
    [ -S "$STATE/queue.sock" ] && break
    sleep 0.2
    i=$((i + 1))
done
if [ -x "$ROOT/openphysics-ctl" ] && OPENPHYSICS_QUEUE_STATE=$STATE "$ROOT/openphysics-ctl" queue status; then
    echo "openphysics-queue is installed: $LABEL, state $STATE, log $STATE/daemon.log"
else
    echo "install.sh: the agent is loaded but its socket does not answer yet; see $STATE/daemon.log" >&2
    exit 1
fi
echo "Jobs whose files lie in ~/Downloads, ~/Documents or ~/Desktop need macOS to let $DEST read them: if such a job"
echo "fails with 'Operation not permitted', allow it in System Settings, Privacy & Security, Files and Folders."
