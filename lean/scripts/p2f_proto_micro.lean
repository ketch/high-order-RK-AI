import RKBound.Scripts.P2fProto2Ring
namespace P2FProto2
set_option Elab.async false
set_option profiler true
set_option profiler.threshold 1
def x1 : E := (Arows.getD 12 []).getD 3 ZERO
def x2 : E := (Arows.getD 11 []).getD 5 ZERO
-- one ring multiplication
theorem m1 : isZero (mul x1 x2) = false := by decide +kernel
-- ten ring multiplications in a chain
theorem m10 : isZero (mul x1 (mul x1 (mul x1 (mul x1 (mul x1 (mul x1 (mul x1 (mul x1 (mul x1 (mul x1 x2)))))))))) = false := by decide +kernel
-- one pmul
theorem pm : (pmul x1.U x2.U).a7 != 0 := by decide +kernel
-- one redF
theorem rf : ((redF (pmul x1.U x2.U)).1.a3) != 0 := by decide +kernel
-- one norm
theorem nm : (norm x1.U x2.U 12345).d != 0 := by decide +kernel
-- one add
theorem ad : isZero (add x1 x2) = false := by decide +kernel
end P2FProto2
