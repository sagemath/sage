/* Check the loaded shared-library set without calling into either consumer. */
#define _GNU_SOURCE
#include <link.h>
#include <string.h>
#include <flint/flint.h>

static int count_flint(struct dl_phdr_info *info, size_t size, void *data)
{
    (void) size;
    const char *name = strrchr(info->dlpi_name, '/');
    name = name ? name + 1 : info->dlpi_name;
    if (strcmp(name, "libflint.so") == 0 ||
        strncmp(name, "libflint.so.", sizeof("libflint.so.") - 1) == 0)
        ++*(int *)data;
    return 0;
}

int main(void)
{
    int copies = 0;
    dl_iterate_phdr(count_flint, &copies);
    return copies != 1 || strcmp(flint_version, FLINT_VERSION) != 0;
}
