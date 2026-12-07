/* macOS compat for LibHR/Geometry/hr_sendrecv.c (Apple libc has no pthread_barrier_t).
 * Only included into a *generated copy* of hr_sendrecv.c (see gen_ninja.pl); the original is untouched.
 * Defines nothing if the platform already provides barriers. */
#ifndef HR_MACOS_PTHREAD_BARRIER_H
#define HR_MACOS_PTHREAD_BARRIER_H
#include <pthread.h>
#include <errno.h>

#ifndef PTHREAD_BARRIER_SERIAL_THREAD
#define PTHREAD_BARRIER_SERIAL_THREAD (-1)

typedef struct {
    pthread_mutex_t mutex;
    pthread_cond_t cond;
    unsigned count;      /* threads required */
    unsigned waiting;    /* threads currently waiting */
    unsigned generation; /* guards against spurious wakeups and barrier reuse */
} pthread_barrier_t;

static inline int pthread_barrier_init(pthread_barrier_t *b, const void *attr, unsigned count) {
    (void)attr;
    if (count == 0) return EINVAL;
    pthread_mutex_init(&b->mutex, NULL);
    pthread_cond_init(&b->cond, NULL);
    b->count = count;
    b->waiting = 0;
    b->generation = 0;
    return 0;
}

static inline int pthread_barrier_wait(pthread_barrier_t *b) {
    pthread_mutex_lock(&b->mutex);
    unsigned gen = b->generation;
    if (++b->waiting == b->count) {
        b->waiting = 0;
        b->generation++;
        pthread_cond_broadcast(&b->cond);
        pthread_mutex_unlock(&b->mutex);
        return PTHREAD_BARRIER_SERIAL_THREAD;
    }
    while (gen == b->generation) {
        pthread_cond_wait(&b->cond, &b->mutex);
    }
    pthread_mutex_unlock(&b->mutex);
    return 0;
}

static inline int pthread_barrier_destroy(pthread_barrier_t *b) {
    pthread_cond_destroy(&b->cond);
    pthread_mutex_destroy(&b->mutex);
    return 0;
}
#endif
#endif
