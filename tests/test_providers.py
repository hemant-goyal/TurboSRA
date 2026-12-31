"""Offline mocked tests for all TurboSRA database providers."""

import httpx

from turbosra.providers import resolve_target
from turbosra.providers.ena import parse_ena_tsv


def test_parse_ena_tsv_prefers_https_direct_fastq() -> None:
    tsv = (
        "run_accession\tstudy_accession\tsample_accession\texperiment_accession\t"
        "scientific_name\tinstrument_platform\tlibrary_layout\texperiment_title\t"
        "fastq_ftp\tfastq_md5\tfastq_bytes\tsra_ftp\tsra_md5\tsra_bytes\n"
        "SRR1274307\tSRP040000\tSRS000001\tSRX000001\tHomo sapiens\tILLUMINA\tPAIRED\tTest run\t"
        "ftp.sra.ebi.ac.uk/vol1/fastq/SRR127/007/SRR1274307/SRR1274307_1.fastq.gz;"
        "ftp.sra.ebi.ac.uk/vol1/fastq/SRR127/007/SRR1274307/SRR1274307_2.fastq.gz\t"
        "aaa111;bbb222\t1000;1200\t"
        "ftp.sra.ebi.ac.uk/vol1/srr/SRR127/007/SRR1274307\tccc333\t800\n"
    )
    records = parse_ena_tsv(tsv)
    assert len(records) == 1
    rec = records[0]
    assert rec.accession == "SRR1274307"
    assert rec.total_bytes == 2200
    assert len(rec.files) == 2
    assert rec.files[0].mirrors[0].url.startswith("https://")
    assert rec.files[0].checksum == "aaa111"
    assert rec.files[0].read_mate == 1
    assert rec.files[1].read_mate == 2


def test_resolve_uniprot_pdb_alphafold_pride_zenodo_ncbi_geo() -> None:
    def handler(request: httpx.Request) -> httpx.Response:
        url = str(request.url)
        if "ebi.ac.uk/ena/portal/api/filereport" in url:
            return httpx.Response(
                200,
                text=(
                    "run_accession\tstudy_accession\tsample_accession\texperiment_accession\t"
                    "scientific_name\tinstrument_platform\tlibrary_layout\texperiment_title\t"
                    "fastq_ftp\tfastq_md5\tfastq_bytes\tsra_ftp\tsra_md5\tsra_bytes\n"
                    "SRR999\tSRP999\tSRS999\tSRX999\tMus musculus\tILLUMINA\tSINGLE\tGEO run\t"
                    "ftp.sra.ebi.ac.uk/vol1/fastq/SRR999/SRR999.fastq.gz\tdeadbeef\t500\t\t\t\n"
                ),
            )
        if "eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch" in url:
            return httpx.Response(200, json={"esearchresult": {"idlist": ["200110004"]}})
        if "eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary" in url:
            return httpx.Response(
                200,
                json={"result": {"200110004": {"bioproject": "PRJNA4321"}}},
            )
        if "rest.uniprot.org/uniprotkb/P04637.json" in url:
            return httpx.Response(
                200,
                json={
                    "entryType": "UniProtKB reviewed (Swiss-Prot)",
                    "proteinDescription": {
                        "recommendedName": {"fullName": {"value": "Cellular tumor antigen p53"}}
                    },
                    "organism": {"scientificName": "Homo sapiens"},
                    "sequence": {"length": 393},
                },
            )
        if "data.rcsb.org/rest/v1/core/entry/1TUP" in url:
            return httpx.Response(
                200,
                json={"struct": {"title": "p53-DNA complex"}, "exptl": [{"method": "X-RAY"}]},
            )
        if "alphafold.ebi.ac.uk/api/prediction/P04637" in url:
            return httpx.Response(
                200,
                json=[
                    {
                        "entryId": "AF-P04637-F1",
                        "gene": "TP53",
                        "organismScientificName": "Homo sapiens",
                        "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v4.cif",
                        "globalMetricValue": 74.2,
                    }
                ],
            )
        if "pride/ws/archive/v2/projects/PXD000561/files" in url:
            return httpx.Response(
                200,
                json=[
                    {
                        "fileName": "adult_heart.raw",
                        "fileSizeBytes": 4096,
                        "checksum": "a" * 40,
                        "publicFileLocations": [
                            {"value": "ftp://ftp.pride.ebi.ac.uk/pride/data/adult_heart.raw"}
                        ],
                    }
                ],
            )
        if "pride/ws/archive/v2/projects/PXD000561" in url:
            return httpx.Response(200, json={"title": "Human Proteome Map"})
        if "zenodo.org/api/records/1234567" in url:
            return httpx.Response(
                200,
                json={
                    "doi": "10.5281/zenodo.1234567",
                    "metadata": {"title": "Example Science Dataset"},
                    "files": [
                        {
                            "key": "counts.tsv.gz",
                            "size": 2048,
                            "checksum": "md5:0123456789abcdef0123456789abcdef",
                            "links": {
                                "self": "https://zenodo.org/api/records/1234567/files/counts.tsv.gz/content"
                            },
                        }
                    ],
                },
            )
        return httpx.Response(404)

    transport = httpx.MockTransport(handler)
    with httpx.Client(transport=transport) as client:
        geo = resolve_target("GSE110004", client)
        assert geo[0].accession == "SRR999"
        assert geo[0].metadata["geo_accession"] == "GSE110004"

        genome = resolve_target("GCF_000005845.2", client)
        assert genome[0].database == "ncbi-datasets"
        assert genome[0].files[0].filename == "GCF_000005845.2_ncbi_dataset.zip"

        uni = resolve_target("P04637", client)
        assert uni[0].title == "Cellular tumor antigen p53"
        assert uni[0].files[0].filename == "P04637.fasta"

        pdb = resolve_target("pdb:1TUP", client)
        assert pdb[0].database == "pdb"
        assert pdb[0].files[0].filename == "1TUP.cif.gz"

        af = resolve_target("alphafold:P04637", client)
        assert af[0].database == "alphafold"
        assert af[0].files[0].filename == "AF-P04637-F1-model_v4.cif"

        pride = resolve_target("PXD000561", client)
        assert pride[0].files[0].checksum_type == "sha1"
        assert pride[0].files[0].mirrors[0].url.startswith("https://")

        zen = resolve_target("10.5281/zenodo.1234567", client)
        assert zen[0].files[0].checksum == "0123456789abcdef0123456789abcdef"
        assert zen[0].files[0].size_bytes == 2048
