// Available physical memory (in bytes)
//
// Asks the operating system directly rather than running a command and
// parsing its text: command output is translated on non-English systems and
// the commands themselves are not always installed (see #188)

// System headers come before the R headers to avoid macro clashes
#if defined(_WIN32)
#include <windows.h>
#elif defined(__APPLE__)
#include <mach/mach.h>
#elif defined(__linux__)
#include <ctype.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#else
#include <unistd.h>
#endif

#include <R.h>
#include <Rinternals.h>

// Every function below returns a negative value when the amount is unknown
#define MEMORY_UNKNOWN -1.0

#if defined(_WIN32)

static double system_memory(void) {

    MEMORYSTATUSEX status;
    status.dwLength = sizeof(status);

    if(!GlobalMemoryStatusEx(&status)) {
        return MEMORY_UNKNOWN;
    }

    return (double) status.ullAvailPhys;

}

#elif defined(__APPLE__)

static double system_memory(void) {

    vm_statistics64_data_t statistics;
    mach_msg_type_number_t count = HOST_VM_INFO64_COUNT;
    vm_size_t page_size = 0;
    mach_port_t host = mach_host_self();

    kern_return_t page_result = host_page_size(host, &page_size);
    kern_return_t statistics_result = host_statistics64(
        host, HOST_VM_INFO64, (host_info64_t) &statistics, &count
    );

    // `mach_host_self` adds a reference on every call
    mach_port_deallocate(mach_task_self(), host);

    if(page_result != KERN_SUCCESS || statistics_result != KERN_SUCCESS) {
        return MEMORY_UNKNOWN;
    }

    // Inactive pages are reclaimed when memory is needed
    return ((double) statistics.free_count + (double) statistics.inactive_count) *
           (double) page_size;

}

#elif defined(__linux__)

// Limits at or above this value mean "no limit" (cgroup v1 has no keyword)
#define MEMORY_UNLIMITED 4611686018427387904.0 // 2^62

#define LINE_LENGTH 4096
#define PATH_LENGTH 8192

// Read the non-negative integer that starts the text (after any blanks)
static double parse_amount(const char *text) {

    while(*text == ' ' || *text == '\t') {
        text++;
    }

    // Also rejects signs, which `strtoull` accepts
    if(!isdigit((unsigned char) *text)) {
        return MEMORY_UNKNOWN;
    }

    errno = 0;
    unsigned long long value = strtoull(text, NULL, 10);

    return errno == 0 ? (double) value : MEMORY_UNKNOWN;

}

// Read a file that holds a single amount
static double read_amount(const char *directory, const char *name) {

    char path[PATH_LENGTH], line[LINE_LENGTH];
    int length = snprintf(path, sizeof(path), "%s/%s", directory, name);

    if(length < 0 || (size_t) length >= sizeof(path)) {
        return MEMORY_UNKNOWN;
    }

    FILE *file = fopen(path, "r");
    if(file == NULL) {
        return MEMORY_UNKNOWN;
    }

    double value = MEMORY_UNKNOWN;
    if(fgets(line, sizeof(line), file) != NULL) {
        value = parse_amount(line);
    }
    fclose(file);

    return value;

}

// Read the amounts that follow the given keys, one key per line
static void read_keys(
    const char *path, const char *const *keys, double *values, int n
) {

    for(int i = 0; i < n; i++) {
        values[i] = MEMORY_UNKNOWN;
    }

    FILE *file = fopen(path, "r");
    if(file == NULL) {
        return;
    }

    char line[LINE_LENGTH];
    while(fgets(line, sizeof(line), file) != NULL) {
        for(int i = 0; i < n; i++) {
            size_t length = strlen(keys[i]);
            if(strncmp(line, keys[i], length) == 0) {
                values[i] = parse_amount(line + length);
            }
        }
    }
    fclose(file);

}

// Memory available on the machine (`root` is only used for testing)
static double machine_memory(const char *root) {

    // These names are never translated; values are in kibibytes
    static const char *const keys[] = {
        "MemAvailable:", "MemFree:", "Buffers:", "Cached:", "SReclaimable:", "Shmem:"
    };
    double values[6];
    char path[PATH_LENGTH];

    snprintf(path, sizeof(path), "%s/proc/meminfo", root);
    read_keys(path, keys, values, 6);

    if(values[0] >= 0) {
        return values[0] * 1024;
    }

    // Kernels before 3.14 do not report "MemAvailable"
    if(values[1] < 0) {
        return MEMORY_UNKNOWN;
    }

    double available = values[1];
    for(int i = 2; i < 5; i++) {
        if(values[i] > 0) {
            available += values[i];
        }
    }
    if(values[5] > 0) { // shared memory is part of "Cached" but is in use
        available -= values[5];
    }

    return available > 0 ? available * 1024 : 0;

}

// Memory left in a single control group
static double group_memory(const char *directory, int version) {

    double limit = read_amount(
        directory, version == 2 ? "memory.max" : "memory.limit_in_bytes"
    );
    double usage = read_amount(
        directory, version == 2 ? "memory.current" : "memory.usage_in_bytes"
    );

    // An unlimited group in version 2 reads "max", which is not an amount
    if(limit < 0 || limit >= MEMORY_UNLIMITED || usage < 0) {
        return MEMORY_UNKNOWN;
    }

    // Usage includes file cache, which is reclaimed when memory is needed
    const char *key = version == 2 ? "inactive_file " : "total_inactive_file ";
    char path[PATH_LENGTH];
    double cache = MEMORY_UNKNOWN;
    int length = snprintf(path, sizeof(path), "%s/memory.stat", directory);
    if(length > 0 && (size_t) length < sizeof(path)) {
        read_keys(path, &key, &cache, 1);
    }
    if(cache > 0) {
        usage = usage > cache ? usage - cache : 0;
    }

    return limit > usage ? limit - usage : 0;

}

// Smallest amount left in a control group and all of its parents
static double hierarchy_memory(const char *mount, const char *group, int version) {

    char directory[PATH_LENGTH];
    size_t mount_length = strlen(mount);

    // Groups outside of a container's view are given relative to it ("/../");
    // only the mount itself is visible for those
    if(strstr(group, "/..") != NULL) {
        group = "";
    }

    int length = snprintf(directory, sizeof(directory), "%s%s", mount, group);
    if(length < 0 || (size_t) length >= sizeof(directory)) {
        return MEMORY_UNKNOWN;
    }

    double smallest = MEMORY_UNKNOWN;
    while(1) {

        double available = group_memory(directory, version);
        if(available >= 0 && (smallest < 0 || available < smallest)) {
            smallest = available;
        }

        // Move to the parent, stopping after the mount
        if(strlen(directory) <= mount_length) {
            break;
        }
        *strrchr(directory, '/') = '\0';

    }

    return smallest;

}

// Whether a comma-separated list of controllers has "memory"
static int has_memory_controller(const char *controllers) {

    while(controllers != NULL) {
        size_t length = strcspn(controllers, ",");
        if(length == 6 && strncmp(controllers, "memory", 6) == 0) {
            return 1;
        }
        controllers = controllers[length] == ',' ? controllers + length + 1 : NULL;
    }

    return 0;

}

// Memory left under job (e.g., SLURM) or container (e.g., Docker) limits
static double limit_memory(const char *root) {

    char path[PATH_LENGTH], line[LINE_LENGTH];

    snprintf(path, sizeof(path), "%s/proc/self/cgroup", root);
    FILE *file = fopen(path, "r");
    if(file == NULL) {
        return MEMORY_UNKNOWN;
    }

    double smallest = MEMORY_UNKNOWN;
    while(fgets(line, sizeof(line), file) != NULL) {

        // Lines are "id:controllers:group" (the group may contain colons)
        line[strcspn(line, "\n")] = '\0';
        char *controllers = strchr(line, ':');
        if(controllers == NULL) {
            continue;
        }
        *controllers++ = '\0';
        char *group = strchr(controllers, ':');
        if(group == NULL) {
            continue;
        }
        *group++ = '\0';

        // Version 2 has the id of zero and no controllers
        int version;
        if(strcmp(line, "0") == 0 && *controllers == '\0') {
            version = 2;
        }else if(has_memory_controller(controllers)) {
            version = 1;
        }else{
            continue;
        }

        snprintf(
            path, sizeof(path), "%s/sys/fs/cgroup%s",
            root, version == 2 ? "" : "/memory"
        );
        double available = hierarchy_memory(path, group, version);
        if(available >= 0 && (smallest < 0 || available < smallest)) {
            smallest = available;
        }

    }
    fclose(file);

    return smallest;

}

static double linux_memory(const char *root) {

    double machine = machine_memory(root);
    double limit = limit_memory(root);

    if(machine < 0) {
        return limit;
    }

    return limit >= 0 && limit < machine ? limit : machine;

}

static double system_memory(void) {
    return linux_memory("");
}

#else // Other Unix

static double system_memory(void) {

#if defined(_SC_AVPHYS_PAGES) && defined(_SC_PAGESIZE)
    long pages = sysconf(_SC_AVPHYS_PAGES);
    long page_size = sysconf(_SC_PAGESIZE);
    if(pages >= 0 && page_size > 0) {
        return (double) pages * (double) page_size;
    }
#endif

    return MEMORY_UNKNOWN;

}

#endif

// Bytes of available memory or `NA` when the system does not say
SEXP r_available_memory(void) {
    double bytes = system_memory();
    return ScalarReal(bytes >= 0 ? bytes : NA_REAL);
}
