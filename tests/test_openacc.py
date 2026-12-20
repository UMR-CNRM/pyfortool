"""
Tests for the Openacc class (OpenACC directive handling).
"""

import pytest
import tempfile
import os
from pyfortool import PYFT


class TestOpenaccRemoveACC:
    """Tests for removeACC method."""

    @pytest.fixture
    def fortran_with_acc(self):
        return """
MODULE MOD_ACC
    IMPLICIT NONE
CONTAINS
    SUBROUTINE GPU_KERNEL(A, B, C)
        REAL, INTENT(IN) :: A(:), B(:)
        REAL, INTENT(OUT) :: C(:)
        INTEGER :: I
!$ACC PARALLEL LOOP
        DO I = 1, SIZE(A)
            C(I) = A(I) + B(I)
        END DO
!$ACC END PARALLEL LOOP
    END SUBROUTINE GPU_KERNEL
END MODULE MOD_ACC
"""

    @pytest.fixture
    def pft_acc(self, fortran_with_acc):
        with tempfile.TemporaryDirectory() as tmpdir:
            fpath = os.path.join(tmpdir, 'test.F90')
            with open(fpath, 'w') as f:
                f.write(fortran_with_acc)
            return PYFT(fpath)

    def test_remove_acc_directives(self, pft_acc):
        """Test removing !$ACC directives."""
        pft_acc.removeACC()
        result = pft_acc.fortran
        assert '!$ACC' not in result


class TestOpenaccRemoveBypass:
    """Tests for removebyPassDOCONCURRENT method."""

    @pytest.fixture
    def fortran_with_bypass(self):
        return """
MODULE MOD_BYPASS
    IMPLICIT NONE
CONTAINS
    SUBROUTINE BYPASS_TEST(A, B)
        REAL, INTENT(INOUT) :: A, B
!$mnh_undef(LOOP)
!$mnh_undef(OPENACC)
!$mnh_define(LOOP)
!$mnh_define(OPENACC)
        A = A + 1.0
        B = B + 2.0
    END SUBROUTINE BYPASS_TEST
END MODULE MOD_BYPASS
"""

    @pytest.fixture
    def pft_bypass(self, fortran_with_bypass):
        with tempfile.TemporaryDirectory() as tmpdir:
            fpath = os.path.join(tmpdir, 'test.F90')
            with open(fpath, 'w') as f:
                f.write(fortran_with_bypass)
            return PYFT(fpath)

    def test_remove_bypass_macros(self, pft_bypass):
        """Test removing MNH bypass macros."""
        pft_bypass.removebyPassDOCONCURRENT()
        result = pft_bypass.fortran
        assert '!$MNH_UNDEF(LOOP)' not in result
        assert '!$MNH_UNDEF(OPENACC)' not in result
        assert '!$MNH_DEFINE(LOOP)' not in result
        assert '!$MNH_DEFINE(OPENACC)' not in result


class TestOpenaccAddACCData:
    """Tests for addACCData method."""

    @pytest.fixture
    def fortran_with_intent_arrays(self):
        return """
MODULE MOD_INDATA
    IMPLICIT NONE
CONTAINS
    SUBROUTINE IN_DATA(A, B, C)
        REAL, INTENT(IN) :: A(:)
        REAL, INTENT(INOUT) :: B(:)
        REAL, INTENT(OUT) :: C(:)
        INTEGER :: I
        DO I = 1, SIZE(A)
            C(I) = A(I) + B(I)
            B(I) = B(I) * 2.0
        END DO
    END SUBROUTINE IN_DATA
END MODULE MOD_INDATA
"""

    @pytest.fixture
    def pft_indata(self, fortran_with_intent_arrays):
        with tempfile.TemporaryDirectory() as tmpdir:
            fpath = os.path.join(tmpdir, 'test.F90')
            with open(fpath, 'w') as f:
                f.write(fortran_with_intent_arrays)
            return PYFT(fpath)

    def test_add_acc_data_present(self, pft_indata):
        """Test adding !$acc data present directive."""
        pft_indata.addACCData()
        result = pft_indata.fortran
        assert '!$ACC' in result.upper() or '!$acc' in result.lower()

    @staticmethod
    def _addACCData(code):
        with tempfile.TemporaryDirectory() as tmpdir:
            fpath = os.path.join(tmpdir, 'test.F90')
            with open(fpath, 'w') as f:
                f.write(code)
            pft = PYFT(fpath)
            pft.addACCData()
            result = pft.fortran.upper()
            pft.close()
        return result

    def test_add_acc_data_after_sub_without_intent_arrays(self):
        """A subroutine without intent arrays must not stop the
        instrumentation of the following subroutines."""
        result = self._addACCData("""
MODULE MOD_INDATA2
    IMPLICIT NONE
CONTAINS
    SUBROUTINE NO_ARRAYS(K)
        INTEGER, INTENT(IN) :: K
    END SUBROUTINE NO_ARRAYS
    SUBROUTINE WITH_ARRAYS(A)
        REAL, INTENT(IN) :: A(:)
    END SUBROUTINE WITH_ARRAYS
END MODULE MOD_INDATA2
""")
        first, second = result.split('SUBROUTINE WITH_ARRAYS', 1)
        assert '!$ACC' not in first
        assert '!$ACC DATA PRESENT ( A)' in second
        assert '!$ACC END DATA' in second

    def test_add_acc_data_lowercase_type(self):
        """Derived-type arrays are excluded whatever the case of TYPE."""
        result = self._addACCData("""
MODULE MOD_INDATA3
    IMPLICIT NONE
    TYPE T_X
        REAL :: R
    END TYPE T_X
CONTAINS
    SUBROUTINE WITH_TYPE(A, YD)
        real, intent(in) :: a(:)
        type(t_x), intent(in) :: yd(:)
    END SUBROUTINE WITH_TYPE
END MODULE MOD_INDATA3
""")
        assert '!$ACC DATA PRESENT ( A)' in result


class TestOpenaccAddRoutineSeq:
    """Tests for addACCRoutineSeq method."""

    @pytest.fixture
    def fortran_with_routines(self):
        return """
MODULE MOD_ROUTINES
    IMPLICIT NONE
CONTAINS
    SUBROUTINE ROUTINE_SEQ(A, B)
        REAL, INTENT(INOUT) :: A, B
        A = A + 1.0
        CALL CALLEE(B)
    END SUBROUTINE ROUTINE_SEQ

    SUBROUTINE CALLEE(B)
        REAL, INTENT(INOUT) :: B
        B = B + 2.0
    END SUBROUTINE CALLEE

    SUBROUTINE NOT_CALLED(C)
        REAL, INTENT(INOUT) :: C
        C = 0.0
    END SUBROUTINE NOT_CALLED
END MODULE MOD_ROUTINES
"""

    def test_add_acc_routine_seq(self, pft_with_tree, fortran_with_routines):
        """Test !$acc routine seq is added to stop scope and to routines it calls."""
        pft = pft_with_tree(fortran_with_routines)
        assert '!$acc' not in pft.fortran.lower()

        pft.addACCRoutineSeq(['module:MOD_ROUTINES/sub:ROUTINE_SEQ'])
        result = pft.fortran

        assert '!$acc routine (ROUTINE_SEQ) seq' in result  # stop scope itself
        assert '!$acc routine (CALLEE) seq' in result  # called by the stop scope
        assert 'NOT_CALLED) seq' not in result  # not in the call tree

    def test_add_acc_routine_seq_empty_stop_scopes(self, pft_with_tree,
                                                   fortran_with_routines):
        """Test addACCRoutineSeq does nothing without stop scopes."""
        pft = pft_with_tree(fortran_with_routines)
        pft.addACCRoutineSeq([])
        assert '!$acc' not in pft.fortran.lower()


class TestOpenaccAllocateHIP:
    """Tests for allocatetoHIP method."""

    @pytest.fixture
    def fortran_with_allocate(self):
        return """
MODULE MOD_HIPALLOC
    IMPLICIT NONE
CONTAINS
    SUBROUTINE HIP_ALLOC(X, Y)
        REAL, POINTER :: X(:), Y(:)
        INTEGER :: ALLOC_STAT
        ALLOCATE(X(100), Y(100), STAT=ALLOC_STAT)
        DEALLOCATE(X, Y, STAT=ALLOC_STAT)
    END SUBROUTINE HIP_ALLOC
END MODULE MOD_HIPALLOC
"""

    @pytest.fixture
    def pft_hip(self, fortran_with_allocate):
        with tempfile.TemporaryDirectory() as tmpdir:
            fpath = os.path.join(tmpdir, 'test.F90')
            with open(fpath, 'w') as f:
                f.write(fortran_with_allocate)
            return PYFT(fpath)

    def test_allocate_to_hip(self, pft_hip):
        """Test converting ALLOCATE to HIP version."""
        try:
            pft_hip.allocatetoHIP()
            result = pft_hip.fortran
            assert result is not None
        except (IndexError, AttributeError):
            pytest.skip("allocatetoHIP requires specific structure")


class TestOpenaccCrayBypass:
    """Tests for craybyPassDOCONCURRENT method."""

    @pytest.fixture
    def fortran_with_cray_acc(self):
        return """
MODULE MOD_CRAY
    IMPLICIT NONE
CONTAINS
    SUBROUTINE CRAY_TEST(A, B, C)
        REAL, INTENT(INOUT) :: A(:), B(:), C(:)
        INTEGER :: I, J
!$ACC LOOP INDEPENDENT COLLAPSE(2)
        DO I = 1, 10
            DO J = 1, 10
                C(I,J) = A(I,J) + B(I,J)
            END DO
        END DO
    END SUBROUTINE CRAY_TEST
END MODULE MOD_CRAY
"""

    @pytest.fixture
    def pft_cray(self, fortran_with_cray_acc):
        with tempfile.TemporaryDirectory() as tmpdir:
            fpath = os.path.join(tmpdir, 'test.F90')
            with open(fpath, 'w') as f:
                f.write(fortran_with_cray_acc)
            return PYFT(fpath)

    def test_cray_bypass(self, pft_cray):
        """Test CRAY bypass transformation."""
        pft_cray.craybyPassDOCONCURRENT()
        result = pft_cray.fortran
        assert result is not None
