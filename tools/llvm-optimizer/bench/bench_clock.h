#ifndef RSSN_BENCH_CLOCK_H
#define RSSN_BENCH_CLOCK_H

#include <stdint.h>
#include <stdlib.h>

#if defined(_WIN32)
#include <windows.h>
#else
#include <time.h>
#endif

static uint64_t now_ns(void) {
#if defined(_WIN32)
  LARGE_INTEGER value, frequency;
  if (!QueryPerformanceFrequency(&frequency) ||
      !QueryPerformanceCounter(&value) || frequency.QuadPart <= 0)
    exit(EXIT_FAILURE);
  const uint64_t ticks = (uint64_t)value.QuadPart;
  const uint64_t hz = (uint64_t)frequency.QuadPart;
  return ticks / hz * UINT64_C(1000000000) +
         ticks % hz * UINT64_C(1000000000) / hz;
#else
  struct timespec ts;
  if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0)
    exit(EXIT_FAILURE);
  return (uint64_t)ts.tv_sec * UINT64_C(1000000000) + ts.tv_nsec;
#endif
}

#endif
