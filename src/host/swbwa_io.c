#include "swbwa_io.h"

#if SWBWA_ENABLE_HADA
#include <errno.h>
#include <libhadafsclient.h>
#include <pthread.h>
#include <stdint.h>
#include <stdlib.h>

#if SWBWA_USE_MPI
#error "HADA I/O currently supports non-MPI plain input/output only"
#endif

enum { IO_HANDLES = 32, IO_LANES = 6, IO_FD_BASE = 0x40000000 };
typedef struct {
    hadafs_file_t stream, lanes[IO_LANES];
    char *path;
    FILE *file;
    int fd, writing, lane_count;
} io_handle_t;

static io_handle_t *handles[IO_HANDLES];
static pthread_mutex_t lifecycle_lock = PTHREAD_MUTEX_INITIALIZER;
static int mounted;
static const char *selected_group;

/* Called before the first index/input open; group is owned by argv. */
int swbwa_io_set_hada_group(const char *group)
{
    if (!group || !*group || mounted) { errno = EINVAL; return -1; }
    selected_group = group;
    return 0;
}

static int mount_locked(void)
{
    const char *group = selected_group ? selected_group : getenv("SWBWA_HADA_GROUP");
    if (mounted) return 0;
    if (!group || !*group) { errno = EINVAL; return -1; }
    if (hadafs_mount((char *)group, 0) != 0) return -1;
    mounted = 1;
    fprintf(stderr, "[HADA I/O] group=%s plain-file backend; independent reader handles\n", group);
    return 0;
}

/* Lifecycle is serial: no handle may be closed while a worker uses it. */
static io_handle_t *lookup(int fd)
{
    return fd >= IO_FD_BASE && fd < IO_FD_BASE + IO_HANDLES
        ? handles[fd - IO_FD_BASE] : NULL;
}

static int bad_handle(hadafs_file_t handle)
{
    return handle == NULL || handle == (void *)(intptr_t)-1;
}

int swbwa_io_open(const char *path, int flags, mode_t mode)
{
    io_handle_t *h;
    int slot, error;
    if (!swbwa_io_hada_path(path)) return open(path, flags, mode);
    if (path[5] != '/' || (flags & O_ACCMODE) == O_RDWR) {
        errno = EINVAL;
        return -1;
    }
    pthread_mutex_lock(&lifecycle_lock);
    for (slot = 0; slot < IO_HANDLES && handles[slot]; ++slot) {}
    if (slot == IO_HANDLES) { errno = EMFILE; goto fail; }
    if (mount_locked() != 0) goto fail;
    h = calloc(1, sizeof(*h));
    if (!h) goto fail;
    h->path = strdup(path + 5);
    if (!h->path) { free(h); goto fail; }
    h->stream = hadafs_open(h->path, flags, mode);
    if (bad_handle(h->stream)) { free(h->path); free(h); goto fail; }
    h->fd = IO_FD_BASE + slot;
    h->writing = (flags & O_ACCMODE) == O_WRONLY;
    handles[slot] = h;
    pthread_mutex_unlock(&lifecycle_lock);
    return h->fd;
fail:
    error = errno;
    pthread_mutex_unlock(&lifecycle_lock);
    errno = error;
    return -1;
}

int swbwa_io_close(int fd)
{
    io_handle_t *h = lookup(fd);
    int i, error = 0;
    if (!h) return close(fd);
    pthread_mutex_lock(&lifecycle_lock);
    /* Writer zero owns the original stream. Readers have a separate stdio cursor. */
    for (i = h->writing ? 1 : 0; i < h->lane_count; ++i) {
        if (h->writing && hadafs_flush(h->lanes[i]) != 0 && !error)
            error = errno ? errno : EIO;
        if (hadafs_close(h->lanes[i]) != 0 && !error) error = errno ? errno : EIO;
    }
    if (h->writing && hadafs_flush(h->stream) != 0 && !error)
        error = errno ? errno : EIO;
    if (hadafs_close(h->stream) != 0 && !error) error = errno ? errno : EIO;
    handles[fd - IO_FD_BASE] = NULL;
    free(h->path);
    free(h);
    pthread_mutex_unlock(&lifecycle_lock);
    if (error) { errno = error; return -1; }
    return 0;
}

static ssize_t stream_read(void *cookie, char *buffer, size_t size)
{
    io_handle_t *h = cookie;
    ssize_t result;
    do { result = hadafs_read(h->stream, buffer, size); }
    while (result < 0 && errno == EINTR);
    return result;
}

static int stream_close(void *cookie)
{
    return swbwa_io_close(((io_handle_t *)cookie)->fd);
}

#ifdef __APPLE__
/* Allows the host-side adapter tests to run on macOS with a mock HADA API. */
static int apple_read(void *cookie, char *buffer, int size)
{ return (int)stream_read(cookie, buffer, (size_t)size); }
static fpos_t apple_seek(void *cookie, fpos_t offset, int whence)
{ return hadafs_lseek(((io_handle_t *)cookie)->stream, offset, whence); }
#else
static int stream_seek(void *cookie, off64_t *offset, int whence)
{
    off_t result = hadafs_lseek(((io_handle_t *)cookie)->stream, *offset, whence);
    if (result < 0) return -1;
    *offset = result;
    return 0;
}
#endif

FILE *swbwa_io_fopen(const char *path, const char *mode)
{
    int fd, error;
    io_handle_t *h;
    if (!swbwa_io_hada_path(path)) return fopen(path, mode);
    if (strcmp(mode, "r") && strcmp(mode, "rb")) { errno = ENOTSUP; return NULL; }
    fd = swbwa_io_open(path, O_RDONLY, 0);
    if (fd < 0) return NULL;
    h = lookup(fd);
#ifdef __APPLE__
    h->file = funopen(h, apple_read, NULL, apple_seek, stream_close);
#else
    {
        cookie_io_functions_t callbacks = {stream_read, NULL, stream_seek, stream_close};
        h->file = fopencookie(h, "rb", callbacks);
    }
#endif
    if (h->file) return h->file;
    error = errno;
    swbwa_io_close(fd);
    errno = error;
    return NULL;
}

int swbwa_io_fileno(FILE *file)
{
    int i;
    for (i = 0; i < IO_HANDLES; ++i)
        if (handles[i] && handles[i]->file == file) return handles[i]->fd;
    return fileno(file);
}

int swbwa_io_stat(const char *path, struct stat *st)
{
    int result, error;
    if (!swbwa_io_hada_path(path)) return stat(path, st);
    if (path[5] != '/') { errno = EINVAL; return -1; }
    pthread_mutex_lock(&lifecycle_lock);
    result = mount_locked();
    if (result == 0) {
        memset(st, 0, sizeof(*st));
        result = hadafs_stat(path + 5, st);
        /* This SDK reports regular objects as 0200000 (also shown by hadash).
         * Translate only that exact type; leave permissions/other types alone. */
        if (result == 0 && (st->st_mode & ~(mode_t)07777) == 0200000)
            st->st_mode = (st->st_mode & 07777) | S_IFREG;
    }
    error = errno;
    pthread_mutex_unlock(&lifecycle_lock);
    errno = error;
    return result;
}

static int prepare_lanes(int fd, int count, int writing)
{
    io_handle_t *h = lookup(fd);
    if (!h) return 0;
    if (count < writing || count > IO_LANES || h->writing != writing) {
        errno = EINVAL;
        return -1;
    }
    if (writing && !h->lane_count) h->lanes[h->lane_count++] = h->stream;
    while (h->lane_count < count) {
        /* Only the initial open may create or truncate the object. */
        hadafs_file_t handle = hadafs_open(h->path, writing ? O_WRONLY : O_RDONLY, 0);
        if (bad_handle(handle)) return -1;
        h->lanes[h->lane_count++] = handle;
    }
    return 0;
}

int swbwa_io_prepare_reads(int fd, int readers)
{ return prepare_lanes(fd, readers, 0); }

int swbwa_io_prepare_writes(int fd, int writers)
{ return prepare_lanes(fd, writers, 1); }

static int position_lane(io_handle_t *h, int worker, off_t offset, int writing)
{
    if (worker < 0 || worker >= h->lane_count || offset < 0 || h->writing != writing) {
        errno = EINVAL;
        return -1;
    }
    off_t pos = hadafs_lseek(h->lanes[worker], offset, SEEK_SET);
    if (pos < 0) return -1;
    if (pos != offset) { errno = EIO; return -1; }
    return 0;
}

ssize_t swbwa_io_pread(int fd, void *buffer, size_t size, off_t offset, int worker)
{
    io_handle_t *h = lookup(fd);
    if (!h) return pread(fd, buffer, size, offset);
    if (position_lane(h, worker, offset, 0)) return -1;
    return hadafs_read(h->lanes[worker], buffer, size);
}

ssize_t swbwa_io_pwrite(int fd, const void *buffer, size_t size, off_t offset, int worker)
{
    io_handle_t *h = lookup(fd);
    if (!h) return pwrite(fd, buffer, size, offset);
    if (position_lane(h, worker, offset, 1)) return -1;
    return hadafs_write(h->lanes[worker], buffer, size);
}

ssize_t swbwa_io_write(int fd, const void *buffer, size_t size)
{
    io_handle_t *h = lookup(fd);
    if (!h) return write(fd, buffer, size);
    if (!h->writing) { errno = EBADF; return -1; }
    return hadafs_write(h->stream, buffer, size);
}

int swbwa_io_shutdown(void)
{
    int i, result = 0;
    pthread_mutex_lock(&lifecycle_lock);
    for (i = 0; i < IO_HANDLES; ++i) {
        if (handles[i]) { errno = EBUSY; result = -1; break; }
    }
    if (!result && mounted) {
        result = hadafs_umount();
        if (!result) mounted = 0;
    }
    if (!result) selected_group = NULL;
    pthread_mutex_unlock(&lifecycle_lock);
    return result;
}
#endif
