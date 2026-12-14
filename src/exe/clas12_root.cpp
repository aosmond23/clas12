
// ---------------------- similar to clas12_yields but for a root output file ----------------------
#include "clas12_root.hpp"
#include <future>
#include <thread>
#include <TFileMerger.h>

// Define the static member
bool csv_data::isGenerated = true;  // Default to true (Generated data)

int main(int argc, char** argv) {
        // Need this to make sure root doesn't break
        ROOT::EnableThreadSafety();

        // Make sure we don't create more threads than files
        // int NUM_THREADS = 4;
        int NUM_THREADS = 1;
        if (getenv("NUM_THREADS") != NULL) NUM_THREADS = atoi(getenv("NUM_THREADS"));

        int num_inputs = argc - 2; // argv[0]=program, argv[1]=output file
        if (NUM_THREADS > num_inputs) {NUM_THREADS = num_inputs;}
        if (NUM_THREADS < 1) {NUM_THREADS = 1;}

        // Make a vector of vectors of strings the size of the number of threads
        std::vector<std::vector<std::string> > infilenames(NUM_THREADS);
        // Get the output file name
        std::string outfilename;

        if (argc >= 2) {
                // First argument is the output file
                outfilename = argv[1];
                // Set the output type based on the output filename; 9/5/24
                csv_data::setOutputType(outfilename);
                // All other files are split evently by the under of threads
                int t = 0;
                for (int i = 2; i < argc; i++) {infilenames[t].push_back(argv[i]); t = (t + 1) % NUM_THREADS;}
        } else {
                return 1;
        }

        bool generated = (outfilename.find("gen") != std::string::npos);

        // auto root_output_file = std::make_shared<RootWriter>(outfilename, generated);

        std::vector<std::shared_ptr<RootWriter>> root_output_files(NUM_THREADS);

        // for (int i = 0; i < NUM_THREADS; i++) {
        // std::string thread_filename =
        //         outfilename + "_thread" + std::to_string(i) + ".root";

        // root_output_files[i] =
        //         std::make_shared<RootWriter>(thread_filename, generated);
        // }

        // for (int i = 0; i < NUM_THREADS; i++) {
        //         std::string thread_filename =
        //                 outfilename.substr(0, outfilename.rfind(".root"))
        //                 + "_thread" + std::to_string(i) + ".root";

        //         root_output_files[i] =
        //                 std::make_shared<RootWriter>(thread_filename, generated);
        // }

        // Store the exact filename used by each thread
        std::vector<std::string> thread_filenames(NUM_THREADS);

        for (int i = 0; i < NUM_THREADS; i++) {

        // Remove the .root extension before adding the thread identifier
        std::string base_filename = outfilename;

        size_t extension_position = base_filename.rfind(".root");

        if (extension_position != std::string::npos) {
                base_filename = base_filename.substr(0, extension_position);
        }

        // Construct the thread-specific filename
        thread_filenames[i] =
                base_filename + "_thread" + std::to_string(i) + ".root";

        std::cout << "Creating thread output: "
                << thread_filenames[i] << std::endl;

        root_output_files[i] =
                std::make_shared<RootWriter>(thread_filenames[i], generated);
        }

        // Make your histograms object as a shared pointer that all the threads will have
        // auto run_files = [&root_output_file, &outfilename](std::vector<std::string> inputs, auto&& thread_id) mutable {
        auto run_files = [&root_output_files, &outfilename](std::vector<std::string> inputs, auto&& thread_id) mutable {
                 // Called once for each thread
                 // Make a new chain to process for this thread
                 auto chain = std::make_shared<TChain>("clas12");

                 // Add every file to the chain
                 for (auto in : inputs) chain->Add(in.c_str());

                 std::cout << "\nTHREAD " << thread_id << std::endl;
                 std::cout << "FILES ASSIGNED = " << inputs.size() << std::endl;

                 for (const auto& f : inputs) {
                 std::cout << f << std::endl;
                 }

                 std::cout << "CHAIN ENTRIES = " << chain->GetEntries() << std::endl;
                                
                 // Run the function over each thread
                 return run<Pass2_Cuts>(std::move(chain), root_output_files[thread_id], thread_id, outfilename); // commented out 9/4/24
         };

        // Make a set of threads (Futures are special threads which return a value)
        std::future<size_t> threads[NUM_THREADS];

        // Define events to be used to get Hz later
        size_t events = 0;

        // Start timer
        auto start = std::chrono::high_resolution_clock::now();
        // For each thread
        for (size_t i = 0; i < NUM_THREADS; i++) {
                // Set the thread to run a task A-Syncroisly
                // The function we run is the first argument (run_files)
                // The functions areruments are all the remaining arguments
                threads[i] = std::async(
                        std::launch::async,
                        run_files,
                        infilenames.at(i),
                        i);
        }

        // For each thread
        for (size_t i = 0; i < NUM_THREADS; i++) {
                // Get the information from the thread in this case how many events each thread actually computed
                events += threads[i].get();
        }

        // root_output_files.clear();

        // if (NUM_THREADS > 1) {
        //         TFileMerger merger;
        //         merger.SetFastMethod(true);
        //         merger.OutputFile(outfilename.c_str(), true);

        //         for (int i = 0; i < NUM_THREADS; i++) {
        //                 std::string thread_filename =
        //                 outfilename + "_thread" + std::to_string(i) + ".root";
        //                 merger.AddFile(thread_filename.c_str());
        //         }

        //         merger.Merge();
        // } else {
        //         std::string thread_filename = outfilename + "_thread0.root";
        //         std::rename(thread_filename.c_str(), outfilename.c_str());
        // }

        // ============================================================
        // CLOSE THREAD OUTPUT FILES
        // ============================================================

        std::cout << "\nClosing individual thread output files..." << std::endl;

        // All threads have finished because we already called future.get()
        root_output_files.clear();


        // ============================================================
        // MERGE THREAD OUTPUT FILES
        // ============================================================

        if (NUM_THREADS > 1) {

        std::cout << "\n========== MERGING ROOT FILES ==========\n";

        TFileMerger merger;

        // Enable fast ROOT merging
        merger.SetFastMethod(false);

        // Create the final output file
        if (!merger.OutputFile(outfilename.c_str(), true)) {
                std::cerr << "ERROR: Could not create merged output file: "
                        << outfilename << std::endl;
                return 1;
        }

        // Add each thread output file
        for (int i = 0; i < NUM_THREADS; i++) {

                std::cout << "Adding: " << thread_filenames[i] << std::endl;

                if (!merger.AddFile(thread_filenames[i].c_str())) {
                std::cerr << "ERROR: Could not add thread file: "
                        << thread_filenames[i] << std::endl;
                return 1;
                }
        }

        // Perform the merge
        std::cout << "\nStarting ROOT merge..." << std::endl;

        if (!merger.Merge()) {
                std::cerr << "ERROR: ROOT file merging failed!" << std::endl;
                return 1;
        }

        std::cout << "\nSuccessfully merged ROOT files!" << std::endl;
        std::cout << "Final output: " << outfilename << std::endl;

        }


        // ============================================================
        // SINGLE THREAD: RENAME OUTPUT FILE
        // ============================================================

        else {

        std::cout << "\nOnly one thread used. Renaming output file..."
                << std::endl;

        if (std::rename(
                thread_filenames[0].c_str(),
                outfilename.c_str()) != 0) {

                std::cerr << "ERROR: Could not rename "
                        << thread_filenames[0]
                        << " to "
                        << outfilename << std::endl;

                return 1;
        }

        std::cout << "Successfully renamed output file to: "
                << outfilename << std::endl;
        }

        // Timer and Hz calculator functions that print at the end
        std::cout.imbue(std::locale("")); // Puts commas in
        std::chrono::duration<double> elapsed_full = (std::chrono::high_resolution_clock::now() - start);
        std::cout << RED << elapsed_full.count() << " sec" << DEF << std::endl;
        std::cout << BOLDYELLOW << events / elapsed_full.count() << " Hz" << DEF << std::endl;

        return 0;
}
