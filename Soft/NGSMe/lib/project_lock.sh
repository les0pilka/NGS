# The directory itself is the stable flock target. A second NGSMe 0.6.9
# cannot replace it by removing a stale marker. Older releases use mkdir.
PROJECT_LOCK_FD= PROJECT_LOCK_ID=
PROJECT_LOCK_MAGIC='NGSMe project flock v1'
unset NGSME_PROJECT_LOCK_FD

project_lock_marker() {
    [[ -f $PROJECT_LOCK && ! -L $PROJECT_LOCK && -O $PROJECT_LOCK &&
        $(stat -c %s -- "$PROJECT_LOCK") == ${#PROJECT_LOCK_MAGIC} &&
        $(< "$PROJECT_LOCK") == "$PROJECT_LOCK_MAGIC" ]]
}

project_lock_claim() {
    local marker
    if [[ -e $PROJECT_LOCK || -L $PROJECT_LOCK ]]; then
        # A legacy directory, symlink or unknown file has no proof of inactivity.
        project_lock_marker || return 1
    else
        # Publish a complete, recognisable marker atomically. If an old
        # release wins its mkdir in the meantime, ln fails without replacing it.
        marker=$(mktemp -- "$CURRENT_PROJECT/.ngsme-lock-XXXXXXXX") || return 1
        if ! { printf '%s' "$PROJECT_LOCK_MAGIC" > "$marker" &&
               sync -d "$marker" && ln -T -- "$marker" "$PROJECT_LOCK"; }; then
            rm -f -- "$marker"
            return 1
        fi
        rm -f -- "$marker"
    fi
    PROJECT_LOCK_ID=$(stat -c '%d:%i' -- "$PROJECT_LOCK")
}

project_lock_acquire() {
    local fd
    command -v flock >/dev/null 2>&1 || { MESSAGE='Для блокировки проекта нужна команда flock (util-linux).'; return 1; }
    PROJECT_LOCK="$CURRENT_PROJECT/.ngsme.lock"
    exec {fd}< "$CURRENT_PROJECT" || { MESSAGE='Не удалось открыть каталог проекта.'; return 1; }
    if ! flock -n "$fd" || ! project_lock_claim; then
        exec {fd}<&-
        MESSAGE='Проект занят другой операцией или осталась неизвестная блокировка .ngsme.lock.'
        return 1
    fi
    PROJECT_LOCK_FD=$fd
    export NGSME_PROJECT_LOCK_FD=$fd
    PROJECT_LOCK_HELD=1
}

project_lock_release() {
    local fd directory=${PROJECT_LOCK%/*}
    # Never flock -u an inherited descriptor. A child still writing after
    # its parent exits must keep the project locked until its own exit.
    exec {PROJECT_LOCK_FD}<&-
    unset NGSME_PROJECT_LOCK_FD
    PROJECT_LOCK_HELD=0
    # Reacquire on an independent open file description. Leave the legacy
    # marker in place if a child still holds the lock or a new run has begun.
    exec {fd}< "$directory" || return 1
    if flock -n "$fd" && project_lock_marker &&
            [[ $(stat -c '%d:%i' -- "$PROJECT_LOCK") == "$PROJECT_LOCK_ID" ]]; then
        rm -f -- "$PROJECT_LOCK"
    fi
    exec {fd}<&-
}
