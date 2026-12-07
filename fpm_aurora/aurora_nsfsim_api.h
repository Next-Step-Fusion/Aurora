#ifndef AURORA_NSFSIM_API_H
#define AURORA_NSFSIM_API_H
#ifdef __cplusplus
extern "C" {
#endif
void aurora_nsfsim_init(int *ierr);
void aurora_nsfsim_step(int *ierr);
void aurora_nsfsim_sync(int *ierr);
void aurora_nsfsim_free(void);
void aurora_nsfsim_error_key(char key[32]);
#ifdef __cplusplus
}
#endif
#endif
