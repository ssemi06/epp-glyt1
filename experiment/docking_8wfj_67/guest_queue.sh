#!/bin/sh
export PATH=/bin:/usr/bin:/sbin:/usr/sbin
/bin/busybox --install -s /bin
mount -t proc proc /proc
mount -t sysfs sys /sys
mount -t devtmpfs devtmpfs /dev
mkdir -p /tmp /mntbin /dev/shm
mount -t tmpfs tmpfs /dev/shm
export LD_LIBRARY_PATH=/lib OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ln -sf /bin/kmod /bin/modprobe
/bin/modprobe virtio_blk
/bin/modprobe vfat
sleep 1
mount -t vfat -o ro /dev/vda1 /mntbin || mount -t vfat -o ro /dev/vda /mntbin
/bin/busybox mkswap /dev/vdb >/dev/null && /bin/busybox swapon /dev/vdb
/mntbin/gnina --version || poweroff -f

run_one() {
    date +%s > "/tmp/$1.start"
    sh "/queue/$1.cmd" > "/tmp/$1.log" 2>&1
    echo "$?" > "/tmp/$1.code"
    date +%s > "/tmp/$1.end"
}

todo=$(cat /queue/ids)
limit=$(cat /queue/limit)
active=""
ticks=0
while [ -n "$todo$active" ]; do
    alive=""
    for id in $active; do
        if [ -s "/tmp/$id.end" ]; then
            echo "__RESULT__ $id $(cat /tmp/$id.start) $(cat /tmp/$id.end) $(cat /tmp/$id.code)"
            cat "/tmp/$id.log"
            echo "__SDF__ $id"
            [ ! -s "/tmp/$id.sdf" ] || base64 "/tmp/$id.sdf"
            echo "__END__ $id"
        else
            alive="$alive $id"
            if [ $((ticks % 8)) -eq 0 ]; then
                stars=$(grep -o '^\**' "/tmp/$id.log" | tail -1 | wc -c)
                echo "__PROGRESS__ $id $stars"
            fi
        fi
    done
    active=$alive
    set -- $active
    slots=$((limit-$#))
    set -- $todo
    while [ "$slots" -gt 0 ] && [ "$#" -gt 0 ]; do
        id=$1
        shift
        run_one "$id" &
        active="$active $id"
        slots=$((slots-1))
        echo "__START__ $id"
    done
    todo="$*"
    ticks=$((ticks+1))
    [ -z "$todo$active" ] || sleep 4
done
echo __ALL_DONE__
poweroff -f
