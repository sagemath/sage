/* Check the shared FLINT used by the executable and its dependencies. */
#define _GNU_SOURCE
#include <dlfcn.h>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#else
#include <link.h>
#endif
#include <string.h>
#include <flint/flint.h>

static int is_flint(const char *path)
{
    if (!path)
        return 0;
    const char *name = strrchr(path, '/');
    name = name ? name + 1 : path;
#ifdef __APPLE__
    size_t length = strlen(name);
    return strncmp(name, "libflint.", sizeof("libflint.") - 1) == 0 &&
           length >= sizeof(".dylib") - 1 &&
           strcmp(name + length - (sizeof(".dylib") - 1), ".dylib") == 0;
#else
    return strcmp(name, "libflint.so") == 0 ||
           strncmp(name, "libflint.so.", sizeof("libflint.so.") - 1) == 0;
#endif
}

struct loaded_libs
{
    int flint, singular, eclib;
};

static void check_image(const char *path, struct loaded_libs *libs)
{
    if (!path)
        return;
    const char *name = strrchr(path, '/');
    name = name ? name + 1 : path;
    libs->flint += is_flint(path);
    libs->singular |= strncmp(name, "libSingular.", sizeof("libSingular.") - 1) == 0 ||
                      strncmp(name, "libSingular-", sizeof("libSingular-") - 1) == 0 ||
                      strncmp(name, "libsingular-Singular-", sizeof("libsingular-Singular-") - 1) == 0;
    libs->eclib |= strncmp(name, "libec.", sizeof("libec.") - 1) == 0;
}

#ifndef __APPLE__
static int check_loaded_libs(struct dl_phdr_info *info, size_t size, void *data)
{
    (void) size;
    check_image(info->dlpi_name, data);
    return 0;
}
#endif

int main(void)
{
    struct loaded_libs libs = {0};
#ifdef __APPLE__
    for (uint32_t i = 0; i < _dyld_image_count(); ++i)
        check_image(_dyld_get_image_name(i), &libs);
#else
    dl_iterate_phdr(check_loaded_libs, &libs);
#endif
#ifdef SAGE_CHECK_SYSTEM_SINGULAR
    if (!libs.singular)
        return 1;
#endif
#ifdef SAGE_CHECK_SYSTEM_ECLIB
    if (!libs.eclib)
        return 1;
#endif
    Dl_info provider;
    return libs.flint != 1 ||
           !dladdr((const void *)flint_cleanup, &provider) ||
           !is_flint(provider.dli_fname) ||
           strcmp(flint_version, FLINT_VERSION) != 0;
}
