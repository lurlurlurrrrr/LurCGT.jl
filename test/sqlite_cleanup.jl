using LurCGT
using Test

# Create an open local database and dummy files representing a closed database,
# including its SQLite WAL and shared-memory companions. Cleanup must report
# and remove the closed files while preserving the open database file. All paths
# are temporary, and open handles are closed even if an assertion fails.
@testset "SQLite closed local DB cleanup" begin
    mktempdir() do tmp
        local_dir = joinpath(tmp, "local-db")
        global_dir = joinpath(tmp, "global-db")
        closed_path = joinpath(local_dir, LurCGT.totxt(SU{3}), "closed.db")

        withenv("LURCGT_LOCALDB_DIR" => local_dir,
                "LURCGT_GLOBALDB_DIR" => global_dir) do
            try
                LurCGT.close_all_sqlite_dbs()
                open_db = LurCGT.get_sqlite_db(SU{2}, :local)

                mkpath(dirname(closed_path))
                for file in (closed_path, string(closed_path, "-wal"), string(closed_path, "-shm"))
                    write(file, UInt8[])
                end

                deleted = LurCGT.delete_closed_local_sqlite_dbs()

                @test normpath(abspath(closed_path)) in deleted
                @test isfile(open_db.file)
                @test !isfile(closed_path)
                @test !isfile(string(closed_path, "-wal"))
                @test !isfile(string(closed_path, "-shm"))
            finally
                LurCGT.close_all_sqlite_dbs()
            end
        end
    end
end

# Check that initialization rejects an invalid symmetry and persists only the
# trivial irrep, without eagerly generating other representations. Repeated
# initialization must remain valid. A separate nontrivial SU5 request must create
# that requested representation and the trivial one while leaving an unrelated
# fundamental absent. Temporary databases make these absence checks meaningful.
@testset "Symmetry initialization saves only the trivial irrep" begin
    @test_throws ArgumentError LurCGT.initialize_symmetry(SU{1}, BigInt; verbose=0)
    mktempdir() do tmp
        withenv("LURCGT_LOCALDB_DIR" => joinpath(tmp, "local"),
                "LURCGT_GLOBALDB_DIR" => joinpath(tmp, "global")) do
            try
                LurCGT.close_all_sqlite_dbs()
                trivial = LurCGT.initialize_symmetry(SU{4}, BigInt; verbose=0)
                @test dimension(trivial) == 1
                @test dimension(LurCGT.load_irep_sqlite(SU{4}, BigInt, (0, 0, 0); verbose=0)) == 1
                @test isnothing(LurCGT.load_irep_sqlite(SU{4}, BigInt, (1, 0, 0); verbose=0))
                @test dimension(LurCGT.initialize_symmetry(SU{4}, BigInt; verbose=0)) == 1
                @test dimension(LurCGT.getNsave_irep(SU{5},BigInt,(1,0,0,0);verbose=0)) == 5
                @test dimension(LurCGT.load_irep_sqlite(SU{5},BigInt,(0,0,0,0);verbose=0)) == 1
                @test isnothing(LurCGT.load_irep_sqlite(SU{5},BigInt,(0,1,0,0);verbose=0))
            finally
                LurCGT.close_all_sqlite_dbs()
            end
        end
    end
end
