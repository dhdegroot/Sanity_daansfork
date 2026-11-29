#include "helpers/io/gene_sorted_entries.hpp"
#include "helpers/io/read_input_files.hpp"
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

template<class T>
void save(const std::filesystem::path& path, const std::vector<T>& values) {
    std::ofstream output(path, std::ios::binary);
    output.write(reinterpret_cast<const char*>(values.data()), values.size()*sizeof(T));
    output.close();
    if (!output) throw std::runtime_error("Cannot write test index");
}

int main(int argc, char** argv) {
    try {
        if (argc != 4 && argc != 5) throw std::runtime_error("Usage: mtx_index matrix threads output [chunk_entries]");
        int rows=0, genes=0, cells=0;
        std::map<int,int> index;
        std::vector<RowBlock> blocks;
        std::vector<double> cell_totals_c, gene_totals_g;
        const std::filesystem::path directory(argv[3]);
        std::filesystem::create_directory(directory);
        // An input that is not sorted by gene is sorted into a temporary file in the output directory of this run.
        MtxSortSettings sort_settings;
        sort_settings.scratch_folder = directory.string();
        if (argc == 5) sort_settings.chunk_entries = std::stoull(argv[4]);
        std::shared_ptr<const sanity::GeneSortedEntries> sorted_entries;
        index_mtx_counts(argv[1], rows, genes, cells, index, blocks, cell_totals_c, gene_totals_g, std::stoi(argv[2]),
                         sort_settings, sorted_entries);
        // The content of the temporary file, as the cells and counts of all its entries.
        std::vector<std::int32_t> sorted_cells;
        std::vector<double> sorted_counts;
        if (sorted_entries) {
            for (const auto& block : blocks) {
                std::vector<sanity::SortedEntry> entries_of_gene(block.nnz);
                sorted_entries->read(block.offset, block.nnz, entries_of_gene.data());
                for (const auto& entry : entries_of_gene) {
                    sorted_cells.push_back(entry.cell);
                    sorted_counts.push_back(entry.count);
                }
            }
            if (sorted_entries->size_in_bytes() != sorted_cells.size()*sizeof(sanity::SortedEntry))
                throw std::runtime_error("Unexpected size of the temporary file");
            save(directory/"sorted_cells.bin", sorted_cells);
            save(directory/"sorted_counts.bin", sorted_counts);
        }
        std::vector<std::int64_t> offsets;
        std::vector<std::uint64_t> entries;
        std::vector<std::int32_t> row_indices;
        for (const auto& block : blocks) {
            offsets.push_back(block.offset);
            entries.push_back(block.nnz);
            row_indices.push_back(block.row_index);
        }
        save(directory/"offsets.bin", offsets);
        save(directory/"entries.bin", entries);
        save(directory/"row_indices.bin", row_indices);
        save(directory/"gene_totals.bin", gene_totals_g);
        save(directory/"cell_totals.bin", cell_totals_c);
        std::ofstream metadata(directory/"dimensions.txt");
        metadata<<rows<<' '<<genes<<' '<<cells<<'\n';
        metadata.close();
        if (!metadata) throw std::runtime_error("Cannot write test dimensions");
    } catch (const std::exception& failure) {
        std::cerr<<failure.what()<<'\n';
        return 1;
    }
}
