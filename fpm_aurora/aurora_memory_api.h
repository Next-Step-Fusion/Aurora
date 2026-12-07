#ifndef AURORA_MEMORY_API_H
#define AURORA_MEMORY_API_H
#include "aurora_nsfsim_api.h"
#ifdef __cplusplus
extern "C" {
#endif

/* Same ABI in the standalone and combined libraries.
 * Keys contain exactly 32 ASCII bytes, padded with spaces (no terminating NUL).
 * int = int32; double = float64; matrices use Fortran column-major order.
 * The table borrows the data pointer; the owner keeps its buffer alive.
 */
typedef struct {
    int size_a;
    int size_b;
    char data_type; /* 'i' or 'd' */
    void *data;
} aurora_array_container;

void nsfsim_data_init(void);
void nsfsim_data_free(void);
void nsfsim_data_inputs_insert(const char key[32], const aurora_array_container *value);
void nsfsim_data_inputs_get(const char key[32], aurora_array_container *value);
void nsfsim_data_inputs_delete(const char key[32]);

#ifdef __cplusplus
}
#endif
#endif
