# -*- coding: utf-8 -*-
"""
LANCER_MATLAB_LIMITE (2 déc. 2026, demandé par l'utilisateur : « 20 cœurs pas plus »)
Lance « matlab -batch <commande> » dans un job Windows dont le temps CPU
total est plafonné à n_coeurs (contrôle de débit CPU, plafond strict). Le
processus est créé suspendu, attaché au job, puis relancé : tous ses
descendants (workers du pool MATLAB, processus Python de CASCADE) sont dans
le job, quel que soit le groupe de processeurs (la machine en a deux, ce qui
empêche de brider les workers par affinité).

Usage : python lancer_matlab_limite.py n_coeurs dossier_depart fichier_log "commande matlab"
Attend la fin de MATLAB et renvoie son code de sortie.
"""
import ctypes
import os
import subprocess
import sys
from ctypes import wintypes

k32 = ctypes.WinDLL('kernel32', use_last_error=True)
ntdll = ctypes.WinDLL('ntdll')


class CPU_RATE(ctypes.Structure):
    _fields_ = [('ControlFlags', wintypes.DWORD), ('CpuRate', wintypes.DWORD)]


def main():
    n_coeurs, dossier, log, commande = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
    n_total = os.cpu_count()
    job = k32.CreateJobObjectW(None, None)
    if not job:
        raise OSError(ctypes.get_last_error(), 'CreateJobObject')
    # JOB_OBJECT_CPU_RATE_CONTROL_ENABLE (1) | HARD_CAP (4) ; CpuRate en 1/100 de % du total
    info = CPU_RATE(0x1 | 0x4, max(1, min(10000, round(10000 * n_coeurs / n_total))))
    if not k32.SetInformationJobObject(job, 15, ctypes.byref(info), ctypes.sizeof(info)):
        raise OSError(ctypes.get_last_error(), 'SetInformationJobObject')
    with open(log, 'w', encoding='utf-8', errors='replace') as f:
        p = subprocess.Popen(['matlab', '-sd', dossier, '-batch', commande], stdout=f, stderr=subprocess.STDOUT,
                             creationflags=0x4, shell=False)   # CREATE_SUSPENDED
        h = k32.OpenProcess(0x1F0FFF, False, p.pid)
        if not k32.AssignProcessToJobObject(job, h):
            p.kill()
            raise OSError(ctypes.get_last_error(), 'AssignProcessToJobObject')
        ntdll.NtResumeProcess(h)
        print('MATLAB %d dans un job plafonné à %d coeurs sur %d (%.1f %%)' % (p.pid, n_coeurs, n_total,
                                                                         info.CpuRate / 100), flush=True)
        code = p.wait()
    print('MATLAB terminé, code %d' % code, flush=True)
    sys.exit(code)


if __name__ == '__main__':
    main()
