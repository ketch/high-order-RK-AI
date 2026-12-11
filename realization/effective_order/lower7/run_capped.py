"""Run a command with a resident-memory cap and a time cap (macOS ignores ulimit -v).
Usage: python3 run_capped.py MAX_RSS_MB MAX_SECONDS cmd args...
Polls the child's RSS every 0.5 s (ps), kills the child (exact PID) when a cap is exceeded, reports peak RSS."""
import subprocess, sys, time
mx, tmax, cmd = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3:]
t0 = time.time()
pr = subprocess.Popen(cmd)
peak = 0
status = "finished"
while pr.poll() is None:
    try:
        rss = int(subprocess.run(["ps", "-o", "rss=", "-p", str(pr.pid)], capture_output=True, text=True).stdout.strip() or 0) // 1024
    except ValueError:
        rss = 0
    peak = max(peak, rss)
    if rss > mx:
        pr.kill(); status = f"KILLED at RSS {rss} MB (cap {mx} MB)"; break
    if time.time() - t0 > tmax:
        pr.kill(); status = f"KILLED at time cap {tmax} s"; break
    time.sleep(0.5)
pr.wait()
print(f"[run_capped] {status}; exit {pr.returncode}; {time.time()-t0:.1f} s; peak RSS {peak} MB", flush=True)
