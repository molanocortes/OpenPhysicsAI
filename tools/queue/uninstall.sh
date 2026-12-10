#!/bin/sh
# uninstall.sh - stops openphysics-queue's LaunchAgent and removes its property list (docs/queue.md). For the owner to run.
#
#   tools/queue/uninstall.sh [--purge]
#
# The daemon stops; jobs that are running go on under their supervisors until they end (openphysics-ctl queue cancel ends
# one first, while the daemon still runs). The state directory (journal, logs, history, the installed binary) stays,
# unless --purge is given and no supervisor of it is alive.
set -eu
STATE=${OPENPHYSICS_QUEUE_STATE:-${NAVIER_QUEUE_STATE:-$HOME/.openphysicsai/queue}}
LABEL=com.openphysicsai.queue
PLIST=$HOME/Library/LaunchAgents/$LABEL.plist
DOMAIN=gui/$(id -u)

if launchctl print "$DOMAIN/$LABEL" >/dev/null 2>&1; then
    launchctl bootout "$DOMAIN/$LABEL"
    echo "stopped $LABEL"
else
    echo "$LABEL was not loaded"
fi
rm -f "$PLIST"
echo "removed $PLIST"
if [ "${1:-}" = "--purge" ]; then
    if pgrep -f "openphysics-queue --supervise $STATE/" >/dev/null 2>&1; then
        echo "uninstall.sh: jobs of $STATE are still running; the state directory is kept" >&2
        exit 1
    fi
    rm -rf "$STATE"
    echo "removed $STATE"
else
    echo "kept $STATE (journal, logs, history); --purge removes it"
fi
