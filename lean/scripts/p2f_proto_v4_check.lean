import RKBound.Scripts.P2fProto4Ring
namespace P2FProto4
set_option Elab.async false
set_option profiler true
set_option profiler.threshold 50
theorem m1 : isZero (mul ((Arows.getD 12 []).getD 3 ZERO) ((Arows.getD 11 []).getD 5 ZERO)) = false := by decide +kernel
theorem c1 : (matvec Arows phi8 == atv8) = true := by decide +kernel
end P2FProto4
