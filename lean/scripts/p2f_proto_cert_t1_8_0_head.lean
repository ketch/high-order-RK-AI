import RKBound.Scripts.P2fCertData7
namespace P2FCert
set_option Elab.async false
set_option profiler true
set_option profiler.threshold 100
theorem t1_8_0 : (matvec Arows (ofV fv_7_0) == ofV atv_8_0) = true := by decide +kernel
theorem t1_8_3 : (matvec Arows (ofV fv_7_3) == ofV atv_8_3) = true := by decide +kernel
theorem t1_8_6 : (matvec Arows (ofV fv_7_6) == ofV atv_8_6) = true := by decide +kernel
