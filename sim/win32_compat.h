// Win32 compatibility surface for the Linux SimDLL.
//
// On Windows this is exactly the three headers the sources included before. Elsewhere it maps
// the handful of Win32 calls the sim makes onto POSIX, so no call site changes:
//   - threads and auto-reset events (CreateThread, CreateEventA, SetEvent, WaitForSingleObject,
//     CloseHandle): a HANDLE is one heap object that is either a joinable thread or an event; a
//     wait on a thread joins it, a wait on an event consumes the signal (auto-reset, as every
//     CreateEventA here passes bManualReset = FALSE)
//   - SRWLOCK as a pthread mutex, QueryPerformanceCounter as CLOCK_MONOTONIC in nanoseconds
//   - Winsock as BSD sockets (SOCKET = int, closesocket = close, WSAStartup a no-op)
//   - GetFileAttributesA as stat(), enough for the directory test in msgtrace.h
//   - __declspec(dllexport) as default visibility; DllMain is never called on Linux
// Nothing here touches the simulation's arithmetic.
#pragma once

#ifdef _WIN32

#include <winsock2.h>
#include <ws2tcpip.h>
#include <windows.h>

#else

#include <arpa/inet.h>
#include <netinet/in.h>
#include <pthread.h>
#include <sched.h>
#include <sys/socket.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#include <condition_variable>
#include <cstdint>
#include <mutex>
#include <thread>

#define __declspec(x) __attribute__((visibility("default")))
#define WINAPI
#define APIENTRY

typedef int BOOL;
typedef uint32_t DWORD;
typedef void* LPVOID;
typedef void* HMODULE;
#define TRUE 1
#define FALSE 0
#define INFINITE 0xFFFFFFFFu

union LARGE_INTEGER {
  int64_t QuadPart;
};

inline BOOL QueryPerformanceCounter(LARGE_INTEGER* counter) {
  timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  counter->QuadPart = static_cast<int64_t>(ts.tv_sec) * 1000000000LL + ts.tv_nsec;
  return TRUE;
}

inline BOOL QueryPerformanceFrequency(LARGE_INTEGER* frequency) {
  frequency->QuadPart = 1000000000LL;
  return TRUE;
}

inline DWORD GetCurrentThreadId() { return static_cast<DWORD>(gettid()); }
inline void Sleep(DWORD ms) { usleep(static_cast<useconds_t>(ms) * 1000u); }
inline BOOL SwitchToThread() { return sched_yield() == 0; }

struct SRWLOCK {
  pthread_mutex_t m;
};
#define SRWLOCK_INIT {PTHREAD_MUTEX_INITIALIZER}
inline void AcquireSRWLockExclusive(SRWLOCK* l) { pthread_mutex_lock(&l->m); }
inline void ReleaseSRWLockExclusive(SRWLOCK* l) { pthread_mutex_unlock(&l->m); }

struct Win32Object {
  bool is_thread = false;
  std::thread thread;
  std::mutex mutex;
  std::condition_variable cv;
  bool signalled = false;
};
typedef Win32Object* HANDLE;

typedef DWORD (*LPTHREAD_START_ROUTINE)(LPVOID);

inline HANDLE CreateThread(void*, size_t, LPTHREAD_START_ROUTINE start, LPVOID arg, DWORD, DWORD*) {
  HANDLE h = new Win32Object();
  h->is_thread = true;
  h->thread = std::thread([start, arg] { start(arg); });
  return h;
}

inline HANDLE CreateEventA(void*, BOOL manual_reset, BOOL initial_state, const char*) {
  if (manual_reset) return nullptr;  // only auto-reset events are mapped
  HANDLE h = new Win32Object();
  h->signalled = initial_state != 0;
  return h;
}

inline BOOL SetEvent(HANDLE h) {
  {
    std::lock_guard<std::mutex> lock(h->mutex);
    h->signalled = true;
  }
  h->cv.notify_one();
  return TRUE;
}

inline DWORD WaitForSingleObject(HANDLE h, DWORD) {
  if (h->is_thread) {
    if (h->thread.joinable()) h->thread.join();
    return 0;
  }
  std::unique_lock<std::mutex> lock(h->mutex);
  h->cv.wait(lock, [h] { return h->signalled; });
  h->signalled = false;
  return 0;
}

inline BOOL CloseHandle(HANDLE h) {
  if (h->is_thread && h->thread.joinable()) h->thread.detach();
  delete h;
  return TRUE;
}

#define INVALID_FILE_ATTRIBUTES 0xFFFFFFFFu
#define FILE_ATTRIBUTE_DIRECTORY 0x10u
inline DWORD GetFileAttributesA(const char* path) {
  struct stat st;
  if (stat(path, &st) != 0) return INVALID_FILE_ATTRIBUTES;
  return S_ISDIR(st.st_mode) ? FILE_ATTRIBUTE_DIRECTORY : 0x80u;
}

typedef int SOCKET;
#define INVALID_SOCKET (-1)
#define SOCKET_ERROR (-1)
#define SD_SEND SHUT_WR
#define SD_BOTH SHUT_RDWR
struct WSADATA {
  int unused;
};
#define MAKEWORD(a, b) ((a) | ((b) << 8))
inline int WSAStartup(int, WSADATA*) { return 0; }
inline int closesocket(SOCKET s) { return close(s); }

#endif
