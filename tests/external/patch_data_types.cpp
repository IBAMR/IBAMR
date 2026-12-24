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

// Check that SAMRAI copies bool, char, and dcomplex cell data between processes,
// that the data ArrayData packs are aligned in the MessageStream buffer, and that
// a stream sized for bool and char data on several boxes has room for them.

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>

#include <tbox/AbstractStream.h>
#include <tbox/Complex.h>
#include <tbox/MessageStream.h>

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

#include <algorithm>
#include <array>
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

template <typename Values>
void
print_values(const std::string& label, const Values& values)
{
    plog << label << ":";
    for (const auto& value : values)
    {
        plog << " " << value;
    }
    plog << "\n";
}

// Pack arrays of several types into one MessageStream, check that the packed data of the double ArrayData are aligned,
// and print the values that unpacking returns.
void
check_alignment()
{
    const std::array<int, 3> ints = { 1, 2, 3 };
    const std::array<double, 5> doubles_5 = { 0.5, 1.5, 2.5, 3.5, 4.5 };
    const std::array<char, 3> chars = { 'a', 'b', 'c' };
    const std::array<double, 2> doubles_2 = { -1.25, 2.75 };
    const std::array<bool, 5> bools = { true, false, true, true, false };
    const std::array<int, 3> int_array_values = { 7, 8, 9 };
    const std::array<double, 2> double_array_values = { 0.25, 0.75 };
    const Box<NDIM> int_box(hier::Index<NDIM>(0, 0), hier::Index<NDIM>(0, 2));
    const Box<NDIM> double_box(hier::Index<NDIM>(0, 0), hier::Index<NDIM>(0, 1));
    ArrayData<NDIM, int> int_array(int_box, 1);
    ArrayData<NDIM, double> double_array(double_box, 1);
    std::copy(int_array_values.begin(), int_array_values.end(), int_array.getPointer());
    std::copy(double_array_values.begin(), double_array_values.end(), double_array.getPointer());
    const IntVector<NDIM> zero(0);

    const int size = AbstractStream::sizeofInt(3) + AbstractStream::sizeofDouble(5) + AbstractStream::sizeofChar(3) +
                     AbstractStream::sizeofDouble(2) + AbstractStream::sizeofBool(5) +
                     int_array.getDataStreamSize(BoxList<NDIM>(int_box), zero) +
                     double_array.getDataStreamSize(BoxList<NDIM>(double_box), zero);
    MessageStream out(size, MessageStream::Write);
    out.pack(ints.data(), 3);
    out.pack(doubles_5.data(), 5);
    out.pack(chars.data(), 3);
    out.pack(doubles_2.data(), 2);
    out.pack(bools.data(), 5);
    int_array.packStream(out, int_box, zero);
    double_array.packStream(out, double_box, zero);
    plog << "packed bytes fit in the stream: " << (out.getCurrentSize() <= size ? "yes" : "no") << "\n";

    // Padding, if any, comes before the data, so the data are the last bytes packed.
    const char* const start = static_cast<const char*>(out.getBufferStart());
    const char* const array_data = start + out.getCurrentIndex() - 2 * sizeof(double);
    const bool aligned = reinterpret_cast<std::uintptr_t>(array_data) % alignof(double) == 0;
    plog << "double ArrayData: " << (aligned ? "aligned" : "misaligned") << "\n";

    MessageStream in(size, MessageStream::Read);
    std::memcpy(in.getBufferStart(), out.getBufferStart(), out.getCurrentSize());
    std::array<int, 3> ints_in;
    std::array<double, 5> doubles_5_in;
    // Only three chars are unpacked. The other two show whether unpack writes past them.
    std::array<char, 5> chars_in = { 'X', 'X', 'X', 'X', 'X' };
    std::array<double, 2> doubles_2_in;
    std::array<bool, 5> bools_in;
    ArrayData<NDIM, int> int_array_in(int_box, 1);
    ArrayData<NDIM, double> double_array_in(double_box, 1);
    in.unpack(ints_in.data(), 3);
    in.unpack(doubles_5_in.data(), 5);
    in.unpack(chars_in.data(), 3);
    in.unpack(doubles_2_in.data(), 2);
    in.unpack(bools_in.data(), 5);
    int_array_in.unpackStream(in, int_box, zero);
    double_array_in.unpackStream(in, double_box, zero);
    std::array<int, 3> int_array_values_in;
    std::array<double, 2> double_array_values_in;
    std::copy_n(int_array_in.getPointer(), 3, int_array_values_in.begin());
    std::copy_n(double_array_in.getPointer(), 2, double_array_values_in.begin());
    print_values("ints", ints_in);
    print_values("5 doubles", doubles_5_in);
    print_values("chars, then 2 chars not unpacked", chars_in);
    print_values("2 doubles", doubles_2_in);
    print_values("bools", bools_in);
    print_values("int array data", int_array_values_in);
    print_values("double array data", double_array_values_in);
}

// Pack data on boxes of 1, 3, and 5 cells into a stream sized by getDataStreamSize(), and count the values that
// unpacking returns correctly.
template <typename T>
void
check_box_list(const std::string& name)
{
    BoxList<NDIM> boxes;
    const std::vector<std::pair<int, int>> bounds = { { 0, 0 }, { 2, 4 }, { 6, 10 } };
    for (const auto& bound : bounds)
    {
        hier::Index<NDIM> lower(0), upper(0);
        lower(0) = bound.first;
        upper(0) = bound.second;
        boxes.appendItem(Box<NDIM>(lower, upper));
    }
    hier::Index<NDIM> data_upper(0);
    data_upper(0) = 10;
    const Box<NDIM> data_box(hier::Index<NDIM>(0), data_upper);
    const IntVector<NDIM> zero(0);
    ArrayData<NDIM, T> source(data_box, 1);
    for (CellIterator<NDIM> ci(data_box); ci; ci++)
    {
        source(ci(), 0) = cell_value<T>(ci());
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
    for (BoxList<NDIM>::Iterator b(boxes); b; b++)
    {
        for (CellIterator<NDIM> ci(b()); ci; ci++)
        {
            ++n_cells;
            if (destination(ci(), 0) == source(ci(), 0))
            {
                ++n_correct;
            }
        }
    }
    plog << name << " boxes of 1, 3, and 5 cells: packed bytes fit in the stream: "
         << (out.getCurrentSize() <= size ? "yes" : "no") << ", values correct " << n_correct << " of " << n_cells
         << "\n";
}
} // namespace

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    { // cleanup dynamically allocated objects prior to shutdown
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "patch_data_types.log");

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

        check_alignment();
        check_box_list<bool>("bool");
        check_box_list<char>("char");
    } // cleanup dynamically allocated objects prior to shutdown
} // main
