*! version 0.2.0  02jul2026
*! stacked duckconnect: open a DuckDB session via Stata's jdbc command.
*! The DuckDB JDBC driver jar must be on the adopath (or use the download
*! option to fetch it into your PERSONAL directory, ~75 MB, one time).
program define _stacked_duckconnect, rclass
    version 17

    syntax [, DOWNLOAD MEMory(string) THREADS(integer 0) DB(string) QUIETly2 ]

    local jarname "duckdb_jdbc.jar"
    local jarurl "https://repo1.maven.org/maven2/org/duckdb/duckdb_jdbc/1.3.2.0/duckdb_jdbc-1.3.2.0.jar"

    capture findfile "`jarname'"
    if _rc {
        if "`download'" == "" {
            display as error "DuckDB JDBC driver (`jarname') not found on your adopath."
            display as error "Fetch it once with:  stacked duckconnect, download"
            display as error "(downloads ~75 MB from Maven Central into your PERSONAL ado directory)"
            exit 601
        }
        local pdir : sysdir PERSONAL
        capture mkdir "`pdir'"
        display as text "downloading DuckDB JDBC driver to `pdir'`jarname' ..."
        copy "`jarurl'" "`pdir'`jarname'", replace
        capture findfile "`jarname'"
        if _rc {
            * PERSONAL may not be on the adopath yet in this session
            adopath ++ "`pdir'"
            capture findfile "`jarname'"
            if _rc {
                display as error "download appeared to succeed but `jarname' still not found"
                exit 601
            }
        }
    }

    * On-disk database so DuckDB can spill to disk (larger-than-memory);
    * default is a fresh temporary database file.
    if "`db'" == "" {
        tempfile duckdb_db
        local db "`duckdb_db'.duckdb"
    }

    jdbc connect, jar("`jarname'") driverclass("org.duckdb.DuckDBDriver") ///
        url("jdbc:duckdb:`db'") user("duck") password("duck")

    if "`memory'" != "" {
        jdbc exec "SET memory_limit = '`memory''"
    }
    if `threads' > 0 {
        jdbc exec "SET threads = `threads'"
    }

    global STACKDID_DUCK_CONNECTED "1"
    global STACKDID_DUCK_DB "`db'"

    if "`quietly2'" == "" {
        display as text "connected to DuckDB (" as result "`db'" as text ")"
    }
    return local db "`db'"
end
