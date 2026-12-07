/* Available memory bandwidth probe (per-thread private arrays, barrier).
 *
 *   gcc -O2 -march=native -pthread -o membw membw.c
 *   taskset -c 48 ./membw 1 48 4      # 1 thread on core 48
 *   taskset -c 48-55 ./membw 8 48 4   # 8 threads on cores 48..55
 *
 * Reports GB/s measured against CLOCK_THREAD_CPUTIME so that preemption by
 * other jobs does not distort the number.  Traffic counts 24 B/element
 * (read a, read b, write c) - a lower bound (store RFO adds ~8 B).
 */
#define _GNU_SOURCE
#include <pthread.h>
#include <sched.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define N (16UL * 1024 * 1024) /* 128 MB per array, 384 MB per thread */

static int reps = 4;
static double sum_bw = 0;
static pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
static pthread_barrier_t bar;

static double now_cpu(void) {
    struct timespec ts;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void *worker(void *arg) {
    long id = (long)arg;
    cpu_set_t set;
    CPU_ZERO(&set);
    CPU_SET((int)id, &set);
    pthread_setaffinity_np(pthread_self(), sizeof(set), &set);

    double *a = malloc(N * 8), *b = malloc(N * 8), *c = malloc(N * 8);
    if (!a || !b || !c) {
        perror("malloc");
        return NULL;
    }
    for (size_t i = 0; i < N; i++) {
        a[i] = 1.0;
        b[i] = 2.0;
        c[i] = 0.0;
    }
    pthread_barrier_wait(&bar);

    double t0 = now_cpu();
    for (int r = 0; r < reps; r++)
        for (size_t i = 0; i < N; i++) c[i] = a[i] + 3.0 * b[i];
    double t1 = now_cpu();

    double bw = (double)N * reps * 24.0 / (t1 - t0) / 1e9;
    pthread_mutex_lock(&mtx);
    sum_bw += bw;
    pthread_mutex_unlock(&mtx);
    free(a);
    free(b);
    free(c);
    return NULL;
}

int main(int argc, char **argv) {
    int nt = argc > 1 ? atoi(argv[1]) : 1;
    int c0 = argc > 2 ? atoi(argv[2]) : 0;
    reps = argc > 3 ? atoi(argv[3]) : 4;
    if (nt < 1 || nt > 64) return 2;
    pthread_barrier_init(&bar, NULL, nt + 1);
    pthread_t th[64];
    for (long i = 0; i < nt; i++) pthread_create(&th[i], NULL, worker, (void *)i);
    pthread_barrier_wait(&bar);
    for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
    printf("threads=%d cores=%d-%d  mean per-core BW=%.2f GB/s  aggregate=%.2f GB/s\n",
           nt, c0, c0 + nt - 1, sum_bw / nt, sum_bw);
    return 0;
}
