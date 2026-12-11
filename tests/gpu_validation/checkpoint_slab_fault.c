#define _GNU_SOURCE
#include <dlfcn.h>
#include <hdf5.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

herr_t H5Dwrite(hid_t dataset, hid_t datatype, hid_t memory, hid_t file,
                hid_t transfer, const void *buffer)
{
    typedef herr_t (*writer_fn)(hid_t, hid_t, hid_t, hid_t, hid_t, const void *);
    writer_fn write_data = (writer_fn)dlsym(RTLD_NEXT, "H5Dwrite");
    if (write_data == NULL) abort();

    static int injected;
    char path[4096], name[16];
    H5FD_mpio_xfer_t mode;
    if (!injected && H5Iget_name(dataset, name, sizeof name) == 6 &&
        strcmp(name, "/q0001") == 0 &&
        H5Fget_name(dataset, path, sizeof path) > 0 &&
        strstr(path, "/step000000000004.tmp/state.h5") != NULL &&
        H5Pget_dxpl_mpio(transfer, &mode) >= 0 && mode == H5FD_MPIO_INDEPENDENT) {
        int rank;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        const char *selected = getenv("ASTR_CHECKPOINT_SLAB_FAULT_RANK");
        const int fail_rank = selected == NULL ? 2 : atoi(selected);
        if (rank == fail_rank) {
            injected = 1;
            fprintf(stderr, "PIO injected single-group rank %d H5Dwrite failure\n", rank);
            return -1;
        }
    }
    return write_data(dataset, datatype, memory, file, transfer, buffer);
}
