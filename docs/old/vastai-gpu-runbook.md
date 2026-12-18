> **Historical record.** This file describes an earlier iteration. See the [current guide](../README.md) before interpreting counts or using commands.

# Renting a GPU on vast.ai: the runbook

Written 30 November 2026, from the two rentals this project actually did: the
gnina screening attempt (26 November, abandoned, see the traps) and the
Boltz-2 run on an RTX A6000 that produced
`data/interim/boltz/predictions/` (27 to 28 November, 8.3 h, about $5).

This is the operational half. The scientific half of the Boltz-2 run, what its
output may and may not be used for, is in `config/boltz2.yaml` under
`measured`, `environment` and `result`, and the environment pins that work are
there too. Read that file before rerunning anything, because the error messages
lead away from the fix.

## 0. Rules that come before any command

- **Renting spends the user's money.** Nothing is rented without the user
  asking for it in that session. An instance left running bills by the hour
  whether or not anything is on the GPU, so destroying it is part of the job,
  not a tidy-up afterwards.
- **The API key never passes through the chat.** The user sets it themselves,
  in their own shell, with the `!` prefix:
  `! ~/.local/bin/vastai set api-key YOUR_KEY_FROM_THAT_PAGE`. Do not ask them
  to paste the key to you, do not echo `~/.config/vastai/vast_api_key`, and do
  not put it in a script or a log.
- **Do not install vast.ai's root CA certificate.** Their console offers it for
  the in-browser terminal. A root certificate you do not need is a root
  certificate you should not add. Everything below works over plain SSH
  without it.
- **Nothing identifying goes to the remote host.** No email addresses, no
  account details, no User-Agent carrying a contact address. The instance is a
  stranger's machine.
- **The machine is ephemeral and so is everything on it.** Whatever is not
  pulled back and verified before `destroy` is gone. The per-structure `.npz`
  files from the Boltz run were left behind deliberately, and `config/boltz2.yaml`
  records that they are gone.

## 1. Install and authenticate

```bash
uv tool install vastai              # lands at ~/.local/bin/vastai, 1.12.0 here
export PATH="$HOME/.local/bin:$PATH"
vastai --version
vastai show instances               # proves the key works and the account is clear
```

The key lives in `~/.config/vastai/vast_api_key`. Check for its presence, never
its contents:

```bash
[ -f ~/.config/vastai/vast_api_key ] && echo "api key file present"
```

Every call below assumes `PATH` includes `~/.local/bin`, or uses
`~/.local/bin/vastai` in full. A bare `vastai` in a fresh shell is the most
common "command not found" in this project's history.

## 2. Find a machine

The query is a single quoted string of `key op value` terms. The options that
mattered here:

```bash
vastai search offers \
  'gpu_ram>=46 num_gpus=1 rentable=true disk_space>=60 inet_down>=200 reliability>0.98' \
  -o 'dph+' --raw
```

- `gpu_ram>=46`, not `gpu_ram>=48`: cards advertise 48 GB and report 49,140 MiB,
  and an exact-48 filter drops real A6000s.
- `num_gpus=1` because Boltz-2 uses one card. Asking for more costs more and
  buys nothing.
- `reliability>0.98` and `verified=true` are worth the price difference. The
  one machine rented without them is the one whose direct SSH never came up.
- `-o 'dph+'` sorts cheapest first (`--order 'dph_total'` is the long form).
- `--raw` gives JSON, which is the only form worth parsing. The table output
  shifts columns between versions.
- `gpu_name=H100_SXM`, or `gpu_name in [H100_SXM,A100_SXM4,L40S,RTX_6000Ada]`,
  narrows by card when the job has a known memory floor.

Note the offer `id` of the row chosen. That is what `create instance` takes, and
it is not the instance id.

## 3. Create the instance

```bash
vastai create instance ${OFFER_ID} \
  --image pytorch/pytorch:2.5.1-cuda12.4-cudnn9-runtime \
  --disk 80 --ssh --direct
```

- The image is the whole environment decision. Take one whose CUDA and torch
  already match what the job needs; fighting a mismatched image on a billed
  machine is how the four cascading failures in `config/boltz2.yaml` happened.
- `--disk` is in GB and is billed. 80 GB held 101 Boltz inputs plus outputs
  plus the MSA comfortably.
- `--ssh --direct` asks for both SSH routes: the proxy (`ssh_host`/`ssh_port`,
  something like `proxy.example.org`) and the direct route
  (`public_ipaddr`/`direct_port_start`).

The reply carries the new instance id. Keep it; every later call needs it.

## 4. Wait for it, then get in

Poll `actual_status` rather than guessing. An instance reports `created` long
before sshd answers:

```bash
until s=$(vastai show instance ${INSTANCE_ID} --raw 2>/dev/null | python3 -c "
import json,sys
d=json.load(sys.stdin)
print(d.get('actual_status'), d.get('ssh_host'), d.get('ssh_port'), d.get('status_msg') or '')
"); echo "$s" | grep -q "^running "; do echo "waiting: $s"; sleep 15; done
echo "READY: $s"
```

Then connect, preferring the proxy route because it works on machines where the
direct ports never open:

```bash
SSH="ssh -p ${SSH_PORT} -o StrictHostKeyChecking=accept-new -o ConnectTimeout=25 root@proxy.example.org"
$SSH 'nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader
      python -c "import torch;print(\"torch\",torch.__version__,\"cuda_ok\",torch.cuda.is_available())"
      df -h / | tail -1; nproc'
```

Confirm the card, the memory, `cuda_ok True` and the disk **before** uploading
anything. That check is one minute of billing and it caught a shared GPU once.

If the key is not accepted, in this order:

```bash
KEY="$(cat ~/.ssh/id_ed25519.pub)"
vastai create ssh-key "$KEY"          # register with the account, once
vastai attach ssh <instance-id> "$KEY"
vastai execute <instance-id> 'cat /root/.ssh/authorized_keys'   # look inside without SSH
```

`vastai execute` runs a command through their control plane and is the only way
to inspect a machine you cannot SSH into. If `authorized_keys` is empty after
attaching, the image ignored the key: set it as an environment variable and
restart the container.

```bash
ENVJSON=$(python3 -c "import json;print(json.dumps({'SSH_PUBLIC_KEY':open(__import__('os').path.expanduser('~/.ssh/id_ed25519.pub')).read().strip(),'CONTAINER_RUNTIME':'runc'}))")
vastai update instance <id> --env "$ENVJSON"     # --env takes JSON, not -e flags
vastai stop instance <id>; vastai start instance <id>
```

`--env "-e KEY=value"` is rejected with `invalid loads value`. It wants a JSON
object. This cost an hour on the gnina machine, and SSH still never came up on
it; the lesson is to abandon a machine that will not let you in rather than
keep paying to debug it.

## 5. Set the environment up without holding the connection

Install in a subshell that logs to a file, and read the log. An SSH session that
dies mid-`pip install` leaves a half-installed environment and no record of why.

```bash
$SSH 'mkdir -p /root/boltz/inputs /root/boltz/out
      (pip install -q boltz -U > /root/boltz/install.log 2>&1; echo "EXIT=$?" >> /root/boltz/install.log)
      tail -5 /root/boltz/install.log'
```

## 6. Upload the inputs, and verify the upload

```bash
scp -P ${SSH_PORT} -o StrictHostKeyChecking=accept-new -q \
    data/interim/boltz/inputs/*.yaml root@proxy.example.org:/root/boltz/inputs/

# or, for a directory tree
rsync -az --info=stats2 -e "ssh -p ${SSH_PORT} -o StrictHostKeyChecking=yes -o BatchMode=yes" \
    data/interim/colab_upload_screen/shard_all/ root@compute.example.org:/root/screen/
```

Then check a hash across the wire, not just a file count:

```bash
$SSH 'ls /root/boltz/inputs/*.yaml | wc -l; md5sum /root/boltz/inputs/001_OLUTASIDENIB.yaml'
echo "local md5: $(md5 -q data/interim/boltz/inputs/001_OLUTASIDENIB.yaml)"
```

macOS has `md5 -q`, Linux has `md5sum`. And for Boltz specifically: **only
`.yaml` or `.fasta` may sit in the input directory.** A stray `receptor.json`
gives `RuntimeError: Unable to parse filetype .json` after the GPU has already
been paid for.

## 7. Launch detached, with a sentinel and a VRAM sampler

This is the part that is easy to get wrong. The first launch here used a plain
`nohup cmd &`, and every launch after it used the fuller form below, because a
backgrounded job over SSH is only reliably detached from the session once it has
its own session id, all three streams redirected away from the terminal, and no
job-table entry: `setsid`, `> /dev/null 2>&1 < /dev/null`, and `disown`.

`$SCRATCH` below is this session's scratchpad directory, written out in full in
real commands.

```bash
$SSH 'cat > /root/boltz/runall.sh <<"EOS"
#!/bin/bash
cd /root/boltz
test ! -e out_all && test ! -e gpumem_all.log || exit 1
( while true; do nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits >> gpumem_all.log; sleep 30; done ) &
S=$!
T0=$(date +%s)
boltz predict inputs --out_dir out_all --no_kernels > runall.log 2>&1
C=$?
T1=$(date +%s)
kill $S 2>/dev/null
N=$(find out_all -name "affinity_*.json" 2>/dev/null | wc -l)
echo "ALLDONE EXIT=$C SECONDS=$((T1-T0)) AFFINITY_FILES=$N PEAK_MIB=$(sort -n gpumem_all.log | tail -1)" >> runall.log
EOS
chmod +x /root/boltz/runall.sh
setsid nohup /root/boltz/runall.sh > /dev/null 2>&1 < /dev/null & disown
sleep 3; ps -eo pid,etimes,args | grep -E "runall.sh|boltz predict" | grep -v grep | head -2'
```

Four things that script does on purpose, all worth copying:

- **A single sentinel line** (`ALLDONE EXIT=... SECONDS=... PEAK_MIB=...`) is
  what the poller greps for. One line that appears exactly once is far more
  reliable than reading a progress bar.
- **The VRAM sampler** is the only way to get peak memory afterwards. The
  48,508 MiB figure quoted in `config/boltz2.yaml` came from it, and it is what
  proves a 40 GB card would not have run the job.
- **Timing is taken inside the script**, so a wall-clock figure exists even if
  every SSH session in between fails.
- **A guard before the expensive call.** The working version refused to start
  when `torch.cuda.is_available()` was `False`, after an earlier run quietly
  spent time on the CPU.

Check once, 25 to 40 seconds in, that the GPU is actually busy
(`nvidia-smi --query-gpu=memory.used,utilization.gpu --format=csv,noheader`).
That catches a failed start while it is still cheap.

## 8. Poll from a background task, never the foreground

Long waits belong in a background Bash task that exits when the sentinel
appears, so the session is free and the exit notifies:

```bash
for i in $(seq 1 85); do
  r=$(ssh -p ${SSH_PORT} -o ConnectTimeout=20 root@proxy.example.org 'grep -m1 "ALLDONE" /root/boltz/runall.log 2>/dev/null' 2>/dev/null)
  if [ -n "$r" ]; then echo "$r"; break; fi
  sleep 300
done
```

Five minutes between polls on an eight-hour job, not twenty seconds. Each poll
is an SSH handshake. And keep the test numeric-safe: a poller written as
`[ "$a" -gt "$b" ]` on strings that may be empty produced 48 lines of
`integer expression expected` in this project's own task output.

One Boltz-specific reading trap: **the affinity phase runs after the structures
and it resumes.** A mid-run line saying `Found some existing affinity
predictions (51), skipping and running only the missing ones` does not mean the
remaining compounds will be skipped, and a part-finished run does not need
`--override`.

## 9. Pull the results back

Stream a tar over SSH's stdout rather than rsyncing a live tree, and exclude
what is not needed:

```bash
mkdir -p data/interim/boltz/predictions
ssh -p ${SSH_PORT} -o ConnectTimeout=25 root@compute.example.org \
  'cd /root/boltz/out_all/boltz_results_inputs/predictions && tar czf - --exclude="*.npz" . 2>/dev/null' \
  > "$SCRATCH/preds.tar.gz"
echo "transfer exit=$? size=$(du -h "$SCRATCH/preds.tar.gz" | cut -f1)"
```

Note the host changed between sections above: a rebooted instance can come back
on a different IP and port. Re-read `ssh_host`/`ssh_port` and
`public_ipaddr`/`direct_port_start` from `show instance --raw` rather than
reusing what you noted an hour ago.

When rsyncing a directory a job is still writing, exclude its temporary files
(`--exclude='*.partial.sdf'` here), or partial work is imported as finished.

## 10. Verify before you destroy, then destroy

The order matters, because `destroy` is irreversible and the machine is the only
other copy.

1. Unpack locally and check each output parses and is complete: every
   prediction has its affinity JSON with the expected keys, its confidence
   JSON, and a CIF that ends in `#` and contains ligand records. A truncated
   transfer looks like a finished one until something reads it.
2. Cross-check the names both ways:

```bash
ssh -p ${SSH_PORT} root@HOST 'ls /root/boltz/out_all/boltz_results_inputs/predictions' | sort > "$SCRATCH/remote.txt"
ls data/interim/boltz/predictions | sort > "$SCRATCH/local.txt"
comm -23 "$SCRATCH/remote.txt" "$SCRATCH/local.txt"     # empty means nothing left behind
```

3. Record what the run cost, from the instance itself:

```bash
vastai show instances --raw | python3 -c "
import json,sys
for i in json.load(sys.stdin):
    print('id', i.get('id'), i.get('gpu_name'), i.get('actual_status'))
    print('\$/hr', i.get('dph_total'), 'uptime h', round((i.get('duration') or 0)/3600,2))
    print('est spend \$', round((i.get('dph_total') or 0)*((i.get('duration') or 0)/3600),2))
"
vastai show invoices --no-color | tail -12
```

4. Then destroy, and confirm the account is clear:

```bash
vastai destroy instance ${INSTANCE_ID} -y
vastai show instances --raw | python3 -c "
import json,sys
d=json.load(sys.stdin); print('instances on the account:', len(d))
[print('  ', i.get('id'), i.get('actual_status'), i.get('dph_total')) for i in d]
if not d: print('  none, account is clear')
"
```

`-y` is required: without it the command waits on a confirmation prompt that a
non-interactive shell never answers, and the instance keeps billing while you
think it is gone. `echo "y" | vastai destroy ...` also works. Verify the empty
list; do not take the command's own output as proof.

## 11. The traps, in one list

| Trap | What it looks like | What to do |
|---|---|---|
| `vastai` not on PATH | `command not found` | `export PATH="$HOME/.local/bin:$PATH"` or call it in full |
| `--env` given shell flags | `invalid loads value` | pass a JSON object |
| Direct SSH never opens | `direct_port_start` stays `-1` | use the proxy host, or abandon the machine |
| Key not in the container | `Permission denied (publickey)` | `attach ssh`, then `SSH_PUBLIC_KEY` in `--env`, then stop and start |
| Job dies with the session | log stops at the last SSH drop | `setsid nohup ... > /dev/null 2>&1 < /dev/null & disown` |
| Destroy hangs | no output, instance still listed | pass `-y` |
| Host moved | SSH times out after a reboot | re-read host and port from `show instance --raw` |
| Stray non-input file | `Unable to parse filetype .json` | keep only `.yaml`/`.fasta` in the input directory |
| Partial files copied | counts look right, parsing fails | exclude temporary patterns, verify tails and hashes |
| Instance forgotten | a bill | destroy, then confirm the list is empty |

## 12. What this project measured, for costing the next run

One compound, meaning an IDH1 dimer plus NADPH plus one ligand, on an RTX A6000
at $0.42/hr: about 170 s per structure once the GPU was not shared, about 54 s
per compound for the affinity phase, 101 inputs in 8.3 h for roughly $5, peak
48,508 MiB of 49,140. The documented floor on an H100 is 38.65 s per complex,
so the real cost here was about 4x that on a slower card at default settings.
Budget from the measured numbers, not the published ones.
