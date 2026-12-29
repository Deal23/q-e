/* Distributed under the GNU General Public License. See License.
 *
 * One producer and multiple independent ph.x processes on one Linux node.
 * A new private directory belongs to one run. The launcher removes it after
 * every worker exits; the read-only mapping lives until process exit.
 */
#define _POSIX_C_SOURCE 200809L
#include <complex.h>
#include <errno.h>
#include <fcntl.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

static int producer_dir = -1;
static void *fields;
static size_t length;

static int open_published(int dir)
{
    const struct timespec pause = {0, 5000000L};
    /* Bounded wait if the producer failed before publishing. */
    for (int i = 0; i < 24000; i++) {
        int fd = openat(dir, "pulay.ready", O_RDONLY | O_CLOEXEC | O_NOFOLLOW | O_NONBLOCK);
        if (fd >= 0 || errno != ENOENT) return fd;
        nanosleep(&pause, NULL);
    }
    return -1;
}

void *qe_ph_pulay_map(int writer, int rows, int modes, const int grid[3],
                      const double complex *patterns)
{
    const char *path = getenv("QE_PRD_PRIVATE_DIR");
    const size_t width = sizeof(double complex);
    struct stat st;
    int fd = -1;
    if (!path || !*path || fields || !grid || !patterns || rows <= 0 || modes <= 0 ||
        (writer != 0 && writer != 1) || grid[0] <= 0 || grid[1] <= 0 || grid[2] <= 0)
        return NULL;

    const uint64_t header[8] = {1, rows, modes, grid[0], grid[1], grid[2], width, 0};
    if ((size_t)modes + rows > (SIZE_MAX - sizeof(header)) / width / modes) return NULL;
    const size_t pattern_bytes = width * modes * modes;
    const size_t offset = sizeof(header) + pattern_bytes;
    length = offset + width * rows * modes;
    if ((off_t)length <= 0 || (size_t)(off_t)length != length) return NULL;

    int dir = open(path, O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC);
    if (dir < 0) return NULL;
    if (fstat(dir, &st) || st.st_uid != geteuid() || (st.st_mode & 077)) goto fail;
    if (writer) {
        if (!fstatat(dir, "pulay.ready", &st, AT_SYMLINK_NOFOLLOW) || errno != ENOENT) goto fail;
        fd = openat(dir, "pulay.building", O_RDWR | O_CREAT | O_EXCL | O_CLOEXEC, 0600);
        if (fd < 0 || posix_fallocate(fd, 0, (off_t)length)) goto fail;
    } else {
        fd = open_published(dir);
    }
    if (fd < 0 || fstat(fd, &st) || !S_ISREG(st.st_mode) || st.st_uid != geteuid() ||
        st.st_size != (off_t)length) goto fail;
    char *mapping = mmap(NULL, length, writer ? PROT_READ | PROT_WRITE : PROT_READ,
                         MAP_SHARED, fd, 0);
    if (mapping == MAP_FAILED) goto fail;
    close(fd);
    if (writer) {
        memcpy(mapping, header, sizeof(header));
        memcpy(mapping + sizeof(header), patterns, pattern_bytes);
        producer_dir = dir;
    } else {
        close(dir);
        if (memcmp(mapping, header, sizeof(header)) ||
            memcmp(mapping + sizeof(header), patterns, pattern_bytes)) {
            munmap(mapping, length);
            return NULL;
        }
    }
    fields = mapping;
    return mapping + offset;

fail:
    if (fd >= 0) close(fd);
    close(dir);
    return NULL;
}

int qe_ph_pulay_publish(void)
{
    if (!fields || producer_dir < 0 || mprotect(fields, length, PROT_READ)) return -1;
    /* linkat publishes the fully written inode without replacing a stale file. */
    if (linkat(producer_dir, "pulay.building", producer_dir, "pulay.ready", 0)) return -1;
    int rc = unlinkat(producer_dir, "pulay.building", 0);
    close(producer_dir);
    producer_dir = -1;
    return rc;
}
