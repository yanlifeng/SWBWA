#ifndef SWBWA_IO_H
#define SWBWA_IO_H

#include <fcntl.h>
#include <stdio.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#ifndef SWBWA_ENABLE_HADA
#define SWBWA_ENABLE_HADA 0
#endif

static inline int swbwa_io_hada_path(const char *path)
{
    return path && strncmp(path, "hada:", 5) == 0;
}

#if SWBWA_ENABLE_HADA
/* Plain-file backend. Open/prepare/close run outside worker tasks.
 * Each positioned reader or writer owns a separate HADA handle and cursor. */
FILE *swbwa_io_fopen(const char *path, const char *mode);
int swbwa_io_set_hada_group(const char *group);
int swbwa_io_fileno(FILE *file);
int swbwa_io_stat(const char *path, struct stat *st);
int swbwa_io_open(const char *path, int flags, mode_t mode);
int swbwa_io_prepare_reads(int fd, int readers);
int swbwa_io_prepare_writes(int fd, int writers);
ssize_t swbwa_io_pwrite(int fd, const void *buffer, size_t size, off_t offset, int worker);
ssize_t swbwa_io_pread(int fd, void *buffer, size_t size, off_t offset, int worker);
ssize_t swbwa_io_write(int fd, const void *buffer, size_t size);
int swbwa_io_close(int fd);
int swbwa_io_shutdown(void);
#else
#define swbwa_io_fopen fopen
#define swbwa_io_fileno fileno
#define swbwa_io_stat stat
#define swbwa_io_open open
#define swbwa_io_write write
#define swbwa_io_close close
static inline int swbwa_io_prepare_reads(int fd, int readers)
{ (void)fd; (void)readers; return 0; }
static inline int swbwa_io_prepare_writes(int fd, int writers)
{ (void)fd; (void)writers; return 0; }
static inline ssize_t swbwa_io_pwrite(int fd, const void *buffer, size_t size,
                                    off_t offset, int worker)
{ (void)worker; return pwrite(fd, buffer, size, offset); }
static inline ssize_t swbwa_io_pread(int fd, void *buffer, size_t size,
                                   off_t offset, int worker)
{ (void)worker; return pread(fd, buffer, size, offset); }
static inline int swbwa_io_shutdown(void) { return 0; }
#endif

#endif
