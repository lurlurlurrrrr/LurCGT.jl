# Keep versioned crystal bases separate from legacy data both in SQLite paths
# and in memory-cache keys. Inject an unversioned entry and require a cache miss,
# then construct and store the current SU3 adjoint. Evict memory data before
# reloading so generator and metric comparisons exercise SQLite persistence.
# Temporary directories and final cleanup isolate the cache state used here.
@testset "crystal basis cache isolation" begin
    mktempdir() do tmp
        env = Dict("LURCGT_LOCALDB_DIR" => joinpath(tmp, "local"),
                   "LURCGT_GLOBALDB_DIR" => joinpath(tmp, "global"))
        @test LurCGT.sqlite_db_path(SU{3}, :global; env) != joinpath(tmp, "global", "SU3.db")
        @test endswith(LurCGT.sqlite_db_path(SU{3}, :local; env, process_id="test"),
                       "test_$(LurCGT.CRYSTAL_BASIS_VERSION).db")
        @test LurCGT.sqlite_db_source_path(SU{3}, :global; env) ==
              LurCGT.sqlite_db_path(SU{3}, :global; env) ==
              LurCGT.sqlite_merge_global_db_path(SU{3}; env)
        withenv("LURCGT_LOCALDB_DIR" => env["LURCGT_LOCALDB_DIR"],
                "LURCGT_GLOBALDB_DIR" => env["LURCGT_GLOBALDB_DIR"]) do
            try
                LurCGT.close_all_sqlite_dbs()
                LurCGT.clear_sqlite_cache!()
                key = LurCGT.irep_cache_key(SU{3}, BigInt, (1, 1))
                legacy = (size_byte=1, value=:legacy)
                LurCGT.IREP_CACHE[key] = legacy
                # An unversioned in-memory entry must not satisfy a versioned lookup.
                @test LurCGT.load_irep_sqlite(SU{3}, BigInt, (1, 1)) === nothing
                rep = LurCGT.getNsave_irep(SU{3}, BigInt, (1, 1))
                @test LurCGT.dimension(rep) == 8
                @test LurCGT.IREP_CACHE[(LurCGT.CRYSTAL_BASIS_VERSION, key)] === rep
                LurCGT.clear_sqlite_cache!()
                loaded = LurCGT.load_irep_sqlite(SU{3}, BigInt, (1, 1))
                @test loaded.Sl == rep.Sl
                @test loaded.innerprod == rep.innerprod
            finally
                LurCGT.close_all_sqlite_dbs()
                LurCGT.clear_sqlite_cache!()
            end
        end
    end
end

# Exercise decompose_space and get_IROP with explicit Float64 spin-one lowering
# matrices rather than exact integer representation objects. The decomposition
# must report the expected irrep and basis dimensions; the operator construction
# must retain the expected label and both matrix axes plus its component axis.
@testset "real-valued lowering operators" begin
    symm = (SU{2},)
    weights = ([(2,), (0,), (-2,)],)
    lowering_ops = ([Float64[0 0 0; sqrt(2) 0 0; 0 sqrt(2) 0]],)

    ortho_vecs, space_list = decompose_space(symm, weights, lowering_ops)
    @test size(ortho_vecs) == (3, 3)
    @test haskey(space_list, ((2,),))

    mwirop = Float64[0 sqrt(2) 0; 0 0 sqrt(2); 0 0 0]
    irop, qlabel = get_IROP(symm, weights, lowering_ops, mwirop)
    @test qlabel == ((2,),)
    @test size(irop) == (3, 3, 3)
end

# Exercise database placement and lifecycle with temporary source and node
# directories. In server mode, global data is staged from the source while
# process-local storage starts fresh; absent sources must also be supported.
# Check lock placement, invalid modes, direct merging to persistent storage,
# and finalization with cleanup in local and server modes. Read the merged rows
# back from the persistent database to check that cleanup does not discard them.
@testset "SQLite environment overrides" begin
    mktempdir() do tmp
        try
            local_dir = joinpath(tmp, "local-db")
            global_dir = joinpath(tmp, "global-db")
            node_local_dir = joinpath(tmp, "node-local-db")
            node_global_dir = joinpath(tmp, "node-global-db")
            empty_local_dir = joinpath(tmp, "empty-local-db")
            empty_global_dir = joinpath(tmp, "empty-global-db")
            fresh_node_local_dir = joinpath(tmp, "fresh-node-local-db")
            fresh_node_global_dir = joinpath(tmp, "fresh-node-global-db")
            process_id = LurCGT.process_local_id()
            symm_name = LurCGT.totxt(SU{2})
            local_copy_key = "sqlite_server_local_copy"
            global_copy_key = "sqlite_server_global_copy"
            payload = UInt8[0x01, 0x02, 0x03]

            withenv("LURCGT_LOCALDB_DIR" => local_dir,
                    "LURCGT_GLOBALDB_DIR" => global_dir) do
                try
                    LurCGT.close_all_sqlite_dbs()
                    local_db = LurCGT.get_sqlite_db(SU{2}, :local)
                    global_db = LurCGT.get_sqlite_db(SU{2}, :global)
                    DBInterface.execute(local_db,
                        "INSERT OR REPLACE INTO irreps (key, data) VALUES (?, ?)",
                        [local_copy_key, payload])
                    DBInterface.execute(global_db,
                        "INSERT OR REPLACE INTO irreps (key, data) VALUES (?, ?)",
                        [global_copy_key, payload])
                finally
                    LurCGT.close_all_sqlite_dbs()
                end
            end

            withenv("LURCGT_RUN_MODE" => "server",
                    "LURCGT_LOCALDB_DIR" => local_dir,
                    "LURCGT_GLOBALDB_DIR" => global_dir,
                    "LURCGT_LOCALDB_DIR_NODE" => node_local_dir,
                    "LURCGT_GLOBALDB_DIR_NODE" => node_global_dir) do
                try
                    LurCGT.close_all_sqlite_dbs()
                    local_node_path = LurCGT.sqlite_db_path(SU{2}, :local; process_id=process_id)
                    global_node_path = LurCGT.sqlite_db_path(SU{2}, :global; process_id=process_id)
                    @test !isfile(local_node_path)
                    @test !isfile(global_node_path)

                    local_db = LurCGT.get_sqlite_db(SU{2}, :local)
                    global_db = LurCGT.get_sqlite_db(SU{2}, :global)

                    @test isfile(local_db.file)
                    @test isfile(global_db.file)
                    @test LurCGT.sqlite_lock_dir() == joinpath(normpath(abspath(node_global_dir)), "locks")
                    # Process-local databases start fresh rather than copying source-local rows.
                    @test first(DBInterface.execute(local_db,
                        "SELECT COUNT(*) AS n FROM irreps WHERE key = ?",
                        [local_copy_key])).n == 0
                    # The node-global database is initialized from the source-global rows.
                    @test first(DBInterface.execute(global_db,
                        "SELECT COUNT(*) AS n FROM irreps WHERE key = ?",
                        [global_copy_key])).n == 1
                finally
                    LurCGT.close_all_sqlite_dbs()
                end
            end

            withenv("LURCGT_RUN_MODE" => "server",
                    "LURCGT_LOCALDB_DIR" => empty_local_dir,
                    "LURCGT_GLOBALDB_DIR" => empty_global_dir,
                    "LURCGT_LOCALDB_DIR_NODE" => fresh_node_local_dir,
                    "LURCGT_GLOBALDB_DIR_NODE" => fresh_node_global_dir) do
                try
                    LurCGT.close_all_sqlite_dbs()
                    local_node_path = LurCGT.sqlite_db_path(SU{2}, :local; process_id=process_id)
                    global_node_path = LurCGT.sqlite_db_path(SU{2}, :global; process_id=process_id)
                    @test !isfile(local_node_path)
                    @test !isfile(global_node_path)

                    local_db = LurCGT.get_sqlite_db(SU{2}, :local)
                    global_db = LurCGT.get_sqlite_db(SU{2}, :global)

                    @test isfile(local_db.file)
                    @test isfile(global_db.file)
                    @test dirname(local_db.file) == joinpath(normpath(abspath(fresh_node_local_dir)), symm_name)
                    @test dirname(global_db.file) == normpath(abspath(fresh_node_global_dir))
                    @test first(DBInterface.execute(local_db, "SELECT COUNT(*) AS n FROM irreps")).n == 0
                    @test first(DBInterface.execute(global_db, "SELECT COUNT(*) AS n FROM irreps")).n == 0
                finally
                    LurCGT.close_all_sqlite_dbs()
                end
            end

            withenv("LURCGT_RUN_MODE" => "invalid") do
                @test_throws ArgumentError LurCGT.sqlite_run_mode()
            end

            withenv("LURCGT_RUN_MODE" => "server",
                    "LURCGT_LOCALDB_DIR" => joinpath(tmp, "unused-source-local"),
                    "LURCGT_GLOBALDB_DIR" => joinpath(tmp, "merge-source-global"),
                    "LURCGT_LOCALDB_DIR_NODE" => joinpath(tmp, "merge-node-local"),
                    "LURCGT_GLOBALDB_DIR_NODE" => joinpath(tmp, "merge-node-global")) do
                try
                    LurCGT.close_all_sqlite_dbs()
                    local_db = LurCGT.get_sqlite_db(SU{2}, :local)
                    source_global_path = LurCGT.sqlite_db_source_path(SU{2}, :global)
                    node_global_path = LurCGT.sqlite_db_path(SU{2}, :global)
                    merge_key = "sqlite_server_source_merge"
                    @test !isfile(source_global_path)
                    @test !isfile(node_global_path)

                    DBInterface.execute(local_db,
                        "INSERT OR REPLACE INTO irreps (key, data) VALUES (?, ?)",
                        [merge_key, payload])
                    result = LurCGT.merge_all_to_global(SU{2}; tables=("irreps",), verbose=0)

                    @test result.merged == 1
                    @test isfile(source_global_path)
                    # A source merge does not create an unnecessary node-global copy.
                    @test !isfile(node_global_path)
                    LurCGT.close_all_sqlite_dbs()
                    source_db = SQLite.DB(source_global_path)
                    try
                        @test first(DBInterface.execute(source_db,
                            "SELECT COUNT(*) AS n FROM irreps WHERE key = ?",
                            [merge_key])).n == 1
                    finally
                        SQLite.close(source_db)
                    end
                finally
                    LurCGT.close_all_sqlite_dbs()
                end
            end

            withenv("LURCGT_LOCALDB_DIR" => joinpath(tmp, "finalize-local"),
                    "LURCGT_GLOBALDB_DIR" => joinpath(tmp, "finalize-global")) do
                try
                    LurCGT.close_all_sqlite_dbs()
                    local_db = LurCGT.get_sqlite_db(SU{2}, :local)
                    local_path = LurCGT.sqlite_db_path(SU{2}, :local)
                    global_path = LurCGT.sqlite_db_path(SU{2}, :global)
                    finalize_key = "sqlite_local_finalize"
                    @test isfile(local_path)
                    @test !isfile(global_path)

                    DBInterface.execute(local_db,
                        "INSERT OR REPLACE INTO irreps (key, data) VALUES (?, ?)",
                        [finalize_key, payload])
                    result = LurCGT.finalize_sqlite!(SU{2}; tables=("irreps",), cleanup=true, verbose=0)

                    @test result.merged == 1
                    @test isfile(global_path)
                    @test !isfile(local_path)
                    global_db = SQLite.DB(global_path)
                    try
                        @test first(DBInterface.execute(global_db,
                            "SELECT COUNT(*) AS n FROM irreps WHERE key = ?",
                            [finalize_key])).n == 1
                    finally
                        SQLite.close(global_db)
                    end
                finally
                    LurCGT.close_all_sqlite_dbs()
                end
            end

            withenv("LURCGT_RUN_MODE" => "server",
                    "LURCGT_GLOBALDB_DIR" => joinpath(tmp, "finalize-source-global"),
                    "LURCGT_LOCALDB_DIR_NODE" => joinpath(tmp, "finalize-node-local"),
                    "LURCGT_GLOBALDB_DIR_NODE" => joinpath(tmp, "finalize-node-global")) do
                try
                    LurCGT.close_all_sqlite_dbs()
                    source_global_path = LurCGT.sqlite_db_source_path(SU{2}, :global)
                    node_global_path = LurCGT.sqlite_db_path(SU{2}, :global)
                    local_path = LurCGT.sqlite_db_path(SU{2}, :local)
                    finalize_key = "sqlite_server_finalize"

                    mkpath(dirname(source_global_path))
                    source_db = SQLite.DB(source_global_path)
                    try
                        LurCGT._init_sqlite_db(source_db)
                        DBInterface.execute(source_db,
                            "INSERT OR REPLACE INTO irreps (key, data) VALUES (?, ?)",
                            [global_copy_key, payload])
                    finally
                        SQLite.close(source_db)
                    end

                    global_db = LurCGT.get_sqlite_db(SU{2}, :global)
                    @test isfile(node_global_path)
                    @test first(DBInterface.execute(global_db,
                        "SELECT COUNT(*) AS n FROM irreps WHERE key = ?",
                        [global_copy_key])).n == 1

                    local_db = LurCGT.get_sqlite_db(SU{2}, :local)
                    DBInterface.execute(local_db,
                        "INSERT OR REPLACE INTO irreps (key, data) VALUES (?, ?)",
                        [finalize_key, payload])
                    result = LurCGT.finalize_sqlite!(SU{2}; tables=("irreps",), cleanup=true, verbose=0)

                    @test result.merged == 1
                    @test isfile(source_global_path)
                    @test !isfile(local_path)
                    @test !isfile(node_global_path)
                    source_db_check = SQLite.DB(source_global_path)
                    try
                        # The new row reaches persistent storage before temporary databases are removed.
                        @test first(DBInterface.execute(source_db_check,
                            "SELECT COUNT(*) AS n FROM irreps WHERE key = ?",
                            [finalize_key])).n == 1
                    finally
                        SQLite.close(source_db_check)
                    end
                finally
                    LurCGT.close_all_sqlite_dbs()
                end
            end
        finally
            LurCGT.close_all_sqlite_dbs()
        end
    end
end

