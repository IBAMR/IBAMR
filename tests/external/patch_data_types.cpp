// ---------------------------------------------------------------------
//
// Copyright (c) 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// Check that SAMRAI copies bool, char, and dcomplex cell data between processes
// (the default mode), that a MessageStream places packed data so that double
// arrays are aligned (mode "alignment"), that a stream sized for bool and char
// data on several boxes has room for them (mode "box_list"), and that statistics are
// gathered through a stream on two processes (mode "statistic_stream").

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>

#include <tbox/AbstractStream.h>
#include <tbox/Complex.h>
#include <tbox/MessageStream.h>
#include <tbox/Statistic.h>
#include <tbox/Statistician.h>

#include <ArrayData.h>
#include <BergerRigoutsos.h>
#include <Box.h>
#include <BoxList.h>
#include <CartesianGridGeometry.h>
#include <CellData.h>
#include <CellVariable.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <RefineAlgorithm.h>
#include <StandardTagAndInitialize.h>

#include <cstdint>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

#include <ibtk/app_namespaces.h>

namespace
{
template <typename T>
T cell_value(const hier::Index<NDIM>& idx);

template <>
bool
cell_value<bool>(const hier::Index<NDIM>& idx)
{
    return (idx(0) + 2 * idx(1)) % 3 == 0;
}

template <>
char
cell_value<char>(const hier::Index<NDIM>& idx)
{
    return static_cast<char>('a' + idx(0) + 6 * idx(1));
}

template <>
dcomplex
cell_value<dcomplex>(const hier::Index<NDIM>& idx)
{
    return dcomplex(idx(0), idx(1));
}

template <typename T>
void
fill_and_check_ghost_values(const std::string& name, Pointer<PatchHierarchy<NDIM>> patch_hierarchy)
{
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<CellVariable<NDIM, T>> var = new CellVariable<NDIM, T>(name);
    const int idx = var_db->registerVariableAndContext(var, var_db->getContext("context"), IntVector<NDIM>(1));
    Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(0);
    level->allocatePatchData(idx);

    // Ghost values start out different from the values they should receive.
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        Pointer<CellData<NDIM, T>> data = patch->getPatchData(idx);
        for (CellIterator<NDIM> ci(data->getGhostBox()); ci; ci++)
        {
            const T value = cell_value<T>(ci());
            (*data)(ci()) = patch->getBox().contains(ci()) ? value : (value == T() ? T(1) : T());
        }
    }

    RefineAlgorithm<NDIM> refine_alg;
    refine_alg.registerRefine(idx, idx, idx, nullptr);
    refine_alg.createSchedule(level)->fillData(0.0);

    int n_received = 0;
    int n_incorrect = 0;
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        Pointer<CellData<NDIM, T>> data = patch->getPatchData(idx);
        for (int src_patch_num = 0; src_patch_num < level->getNumberOfPatches(); ++src_patch_num)
        {
            if (level->getMappingForPatch(src_patch_num) == IBTK_MPI::getRank())
            {
                continue;
            }
            const Box<NDIM> received_box = data->getGhostBox() * level->getBoxForPatch(src_patch_num);
            for (CellIterator<NDIM> ci(received_box); ci; ci++)
            {
                ++n_received;
                if ((*data)(ci()) != cell_value<T>(ci()))
                {
                    ++n_incorrect;
                }
            }
        }
    }
    level->deallocatePatchData(idx);

    plog << name << " values received from other processes: " << IBTK_MPI::sumReduction(n_received)
         << ", incorrect: " << IBTK_MPI::sumReduction(n_incorrect) << "\n";
}
template <typename T>
void
print_values(const std::string& label, const T* data, const int n)
{
    plog << label << ":";
    for (int i = 0; i < n; ++i) plog << " " << data[i];
    plog << "\n";
}

// Pack arrays of several types into one MessageStream, print where the data of
// each double array start, then unpack and print the values. A pack can align the
// cursor first, so the data start at the cursor after the pack less their size.
void
check_alignment()
{
    const int ints[3] = { 1, 2, 3 };
    const double doubles_5[5] = { 0.5, 1.5, 2.5, 3.5, 4.5 };
    // Only three chars are packed; the fourth shows whether more bytes are copied.
    const char chars[4] = { 'a', 'b', 'c', 'Z' };
    const double doubles_2[2] = { -1.25, 2.75 };
    const bool bools[5] = { true, false, true, true, false };
    const Box<NDIM> int_box(hier::Index<NDIM>(0, 0), hier::Index<NDIM>(0, 2));
    const Box<NDIM> double_box(hier::Index<NDIM>(0, 0), hier::Index<NDIM>(0, 1));
    ArrayData<NDIM, int> int_array(int_box, 1);
    ArrayData<NDIM, double> double_array(double_box, 1);
    for (int i = 0; i < 3; ++i) int_array.getPointer()[i] = 7 + i;
    for (int i = 0; i < 2; ++i) double_array.getPointer()[i] = 0.25 + 0.5 * i;
    const IntVector<NDIM> zero(0);

    const int size = AbstractStream::sizeofInt(3) + AbstractStream::sizeofDouble(5) + AbstractStream::sizeofChar(3) +
                     AbstractStream::sizeofDouble(2) + AbstractStream::sizeofBool(5) +
                     int_array.getDataStreamSize(BoxList<NDIM>(int_box), zero) +
                     double_array.getDataStreamSize(BoxList<NDIM>(double_box), zero);
    MessageStream out(size, MessageStream::Write);
    std::vector<int> offsets;
    offsets.push_back(out.getCurrentIndex());
    out.pack(ints, 3);
    offsets.push_back(out.getCurrentIndex());
    out.pack(doubles_5, 5);
    offsets.push_back(out.getCurrentIndex());
    out.pack(chars, 3);
    offsets.push_back(out.getCurrentIndex());
    out.pack(doubles_2, 2);
    offsets.push_back(out.getCurrentIndex());
    out.pack(bools, 5);
    offsets.push_back(out.getCurrentIndex());
    int_array.packStream(out, int_box, zero);
    offsets.push_back(out.getCurrentIndex());
    double_array.packStream(out, double_box, zero);
    const int end = out.getCurrentIndex();
    plog << "stream size " << size << ", bytes packed " << out.getCurrentSize() << "\n";
    print_values("offsets", offsets.data(), static_cast<int>(offsets.size()));
    const char* const start = static_cast<const char*>(out.getBufferStart());
    const int n_bytes = static_cast<int>(sizeof(double));
    const std::vector<std::pair<std::string, int>> double_arrays = { { "5 doubles", offsets[2] - 5 * n_bytes },
                                                                     { "2 doubles", offsets[4] - 2 * n_bytes },
                                                                     { "double ArrayData", end - 2 * n_bytes } };
    for (const auto& double_array : double_arrays)
    {
        const bool aligned = reinterpret_cast<std::uintptr_t>(start + double_array.second) % alignof(double) == 0;
        plog << double_array.first << ": data start at " << double_array.second << ", "
             << (aligned ? "aligned" : "misaligned") << "\n";
    }

    MessageStream in(size, MessageStream::Read);
    std::memcpy(in.getBufferStart(), out.getBufferStart(), out.getCurrentSize());
    int ints_in[3];
    double doubles_5_in[5];
    // The sentinels after the three chars show whether unpack writes past them.
    char chars_in[5] = { 'X', 'X', 'X', 'X', 'X' };
    double doubles_2_in[2];
    bool bools_in[5];
    ArrayData<NDIM, int> int_array_in(int_box, 1);
    ArrayData<NDIM, double> double_array_in(double_box, 1);
    in.unpack(ints_in, 3);
    in.unpack(doubles_5_in, 5);
    in.unpack(chars_in, 3);
    in.unpack(doubles_2_in, 2);
    in.unpack(bools_in, 5);
    int_array_in.unpackStream(in, int_box, zero);
    double_array_in.unpackStream(in, double_box, zero);
    print_values("ints", ints_in, 3);
    print_values("5 doubles", doubles_5_in, 5);
    plog << "chars: " << std::string(chars_in, 3) << "\n";
    plog << "bytes after chars: " << static_cast<int>(chars_in[3]) << " " << static_cast<int>(chars_in[4]) << "\n";
    print_values("2 doubles", doubles_2_in, 2);
    print_values("bools", bools_in, 5);
    print_values("int array data", int_array_in.getPointer(), 3);
    print_values("double array data", double_array_in.getPointer(), 2);
}

// Size a MessageStream for boxes of 1, 3, and 5 cells with getDataStreamSize(), pack the boxes, and print both byte
// counts and how many values come back. The stream rounds the bytes of each box up to a multiple of four, so the size
// must be summed box by box.
template <typename T>
void
check_box_list(const std::string& name)
{
    hier::Index<NDIM> lower(0), upper(0);
    upper(0) = 10;
    const Box<NDIM> data_box(lower, upper);
    BoxList<NDIM> boxes;
    const int ends[3][2] = { { 0, 0 }, { 2, 4 }, { 6, 10 } };
    for (const auto& end : ends)
    {
        hier::Index<NDIM> box_lower(0), box_upper(0);
        box_lower(0) = end[0];
        box_upper(0) = end[1];
        boxes.appendItem(Box<NDIM>(box_lower, box_upper));
    }
    const IntVector<NDIM> zero(0);
    ArrayData<NDIM, T> source(data_box, 1);
    for (int i = 0; i <= 10; ++i)
    {
        hier::Index<NDIM> idx(0);
        idx(0) = i;
        source.getPointer()[i] = cell_value<T>(idx);
    }
    const int size = source.getDataStreamSize(boxes, zero);
    MessageStream out(size, MessageStream::Write);
    source.packStream(out, boxes, zero);
    MessageStream in(size, MessageStream::Read);
    std::memcpy(in.getBufferStart(), out.getBufferStart(), out.getCurrentSize());
    ArrayData<NDIM, T> destination(data_box, 1);
    destination.fillAll(T());
    destination.unpackStream(in, boxes, zero);
    int n_cells = 0, n_correct = 0;
    for (const auto& end : ends)
    {
        for (int i = end[0]; i <= end[1]; ++i)
        {
            ++n_cells;
            if (destination.getPointer()[i] == source.getPointer()[i]) ++n_correct;
        }
    }
    plog << name << " boxes of 1, 3, and 5 cells: stream size " << size << ", bytes packed " << out.getCurrentSize()
         << ", values correct " << n_correct << " of " << n_cells << "\n";
}

// Record statistics on both processes, gather them to process 0, and print
// what process 0 receives. Statistician::finalize() requires each statistic to
// have the same sequence length on every process, and the patch numbers in
// each sequence entry to be 0 to N - 1 across processes; the number of patch
// records in each sequence entry differs.
void
check_statistic_stream()
{
    Statistician* statistician = Statistician::getStatistician();
    Pointer<Statistic> proc_stat = statistician->getStatistic("proc values", "PROC_STAT");
    Pointer<Statistic> patch_stat = statistician->getStatistic("patch values", "PATCH_STAT");
    if (IBTK_MPI::getRank() == 0)
    {
        proc_stat->recordProcStat(0.5, 0);
        proc_stat->recordProcStat(0.75, 1);
        proc_stat->recordProcStat(1.25, 2);
        patch_stat->recordPatchStat(2, 20.0, 0);
        // Sequence entry 1 has no patch records.
        patch_stat->recordPatchStat(1, 40.0, 2);
    }
    else
    {
        proc_stat->recordProcStat(1.5, 0);
        proc_stat->recordProcStat(2.5, 1);
        proc_stat->recordProcStat(3.5, 2);
        patch_stat->recordPatchStat(0, 10.0, 0);
        patch_stat->recordPatchStat(1, 11.0, 0);
        // Sequence entry 1 has no patch records.
        patch_stat->recordPatchStat(0, 30.0, 2);
    }
    statistician->finalize();
    if (IBTK_MPI::getRank() != 0) return;
    const int proc_id = statistician->getProcStatId("proc values");
    for (int seq = 0; seq < statistician->getGlobalProcStatSequenceLength(proc_id); ++seq)
    {
        plog << "proc values, sequence " << seq << ":";
        for (int proc = 0; proc < IBTK_MPI::getNodes(); ++proc)
        {
            plog << " " << statistician->getGlobalProcStatValue(proc_id, seq, proc);
        }
        plog << "\n";
    }
    const int patch_id = statistician->getPatchStatId("patch values");
    for (int seq = 0; seq < statistician->getGlobalPatchStatSequenceLength(patch_id); ++seq)
    {
        const int n_patches = statistician->getGlobalPatchStatNumberPatches(patch_id, seq);
        plog << "patch values, sequence " << seq << ", " << n_patches << " patches:";
        for (int patch = 0; patch < n_patches; ++patch)
        {
            plog << " " << statistician->getGlobalPatchStatValue(patch_id, seq, patch) << " (process "
                 << statistician->getGlobalPatchStatPatchMapping(patch_id, seq, patch) << ")";
        }
        plog << "\n";
    }
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    { // cleanup dynamically allocated objects prior to shutdown
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "patch_data_types.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        const std::string mode =
            input_db->keyExists("test") ? input_db->getDatabase("test")->getString("mode") : "ghost_fill";
        if (mode == "box_list")
        {
            check_box_list<bool>("bool");
            check_box_list<char>("char");
            return 0;
        }
        if (mode == "alignment")
        {
            check_alignment();
            return 0;
        }
        if (mode == "statistic_stream")
        {
            check_statistic_stream();
            return 0;
        }

        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector = new StandardTagAndInitialize<NDIM>(
            "StandardTagAndInitialize", nullptr, app_initializer->getComponentDatabase("StandardTagAndInitialize"));
        Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
        Pointer<LoadBalancer<NDIM>> load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
            new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                        app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                        error_detector,
                                        box_generator,
                                        load_balancer);
        gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);

        fill_and_check_ghost_values<bool>("bool", patch_hierarchy);
        fill_and_check_ghost_values<char>("char", patch_hierarchy);
        fill_and_check_ghost_values<dcomplex>("dcomplex", patch_hierarchy);
    } // cleanup dynamically allocated objects prior to shutdown
} // main
