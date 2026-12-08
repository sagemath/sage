// Pass a FLINT integer through eclib's matrix API, then exercise the FLINT
// operation required by current eclib. This catches header/library mismatches.
#include <eclib/linalg.h>
#include <flint/fmpz_mat.h>

int main()
{
    fmpz_t value, result;
    fmpz_init_set_si(value, 42);
    mat matrix(1, 1);
    matrix.set(1, 1, INT(value));
    fmpz_clear(value);

    INT determinant = matrix.determinant();
    determinant.get_fmpz(result);
    int ok = fmpz_equal_si(result, 42);

    fmpz_mat_t input, smith, left, right;
    fmpz_mat_init(input, 1, 1);
    fmpz_mat_init(smith, 1, 1);
    fmpz_mat_init(left, 1, 1);
    fmpz_mat_init(right, 1, 1);
    fmpz_set(fmpz_mat_entry(input, 0, 0), result);
    fmpz_mat_snf_transform(smith, left, right, input);
    ok = ok && fmpz_equal_si(fmpz_mat_entry(smith, 0, 0), 42);

    fmpz_mat_clear(right);
    fmpz_mat_clear(left);
    fmpz_mat_clear(smith);
    fmpz_mat_clear(input);
    fmpz_clear(result);
    return !ok;
}
