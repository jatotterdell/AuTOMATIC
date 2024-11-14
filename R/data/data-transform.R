# Setup ----
library(dplyr)
library(lubridate)
library(forcats)
library(qs)

readRenviron(".env")


# Functions ----
source(file.path("R", "middleware", "trial_params.R"))
source(file.path("R", "middleware", "functions.R"))

next_due_date <- function(x, age) {
  d <- day(x)
  m <- floor_date(x, "month")
  m_add <- ifelse(
    age %in% c(2, 4), 2,
    ifelse(age %in% c(6, 12), 6,
      ifelse(age == 18, 36, NA_real_)
    )
  )
  nxt <- m + months(m_add)
  d_nxt <- days_in_month(nxt)
  day(nxt) <- d_nxt
  nxt <- nxt + days(pmax(0, d - d_nxt))
  return(nxt)
}
# next_due_date(c(date("2022-12-31"), date("2022-12-29"), date("2022-07-31")), c(2, 2, 2))


# Raw data ----
raw_data <- qs::qread(
  file.path(Sys.getenv("AUTOMATIC_RDS"), "data-redcap.qs")
) |>
  mutate(
    date_vaccine_due = as_date(date_vaccine_due),
    date_of_vaccination_administration = as_date(date_of_vaccination_administration),
    expected_date_sms_sent = as_date(expected_date_sms_sent),
    actual_date_sms_sent = as_date(actual_date_sms_sent)
  )


# Manual fixes for duplicate child records ----
# Some children have record at two sites (mostly PDS and SHP)
# There's only 27 of them
# I have manually assessed these and chosen to keep one of them on the following basis:
# - if they have a vaccination administration record associated with the due date, keep that clinic
# - otherwise, keep clinic with most recent vaccination
# - otherwise, arbitrarily just chose one clinic to keep
# raw_data |>
#   count(child_id, current_eligible_vaccination) |>
#   filter(n > 1)
# raw_data |>
#   filter(child_id == "F2E18DDA25603B3F5774D84021D9D91B426ACAE0E7B02BDC06DD98EC91B6328C") |>
#   arrange(clinic_id, date_vaccine_due) |>
#   print(width = Inf)
raw_data <- raw_data |>
  filter(
    !(child_id == "0D87620BA41009A5E71E739E61629A7E9B1362B064E576841DCE734A9E38B022" & clinic_id == "PDS"),
    !(child_id == "1915016EA5FD5910DC764F64E7BADD8FBFF3EE75ED7DC11F0C5C0B222B59F264" & clinic_id == "SHP"),
    !(child_id == "1C3B7238D19B1BB03051BA2CBFF961C9FC2E04215C55E45E4108C6C15CDA5602" & clinic_id == "SHP"),
    !(child_id == "261C3738B55D2CDF8A94573B9D04DAC2AA58ABFB2B4E95390CF55A337BC9F5AF" & clinic_id == "PDS"),
    !(child_id == "27E2B6E52885495E9CF2CE7D25BB9430DEEF006CD03244653099C7EE5D0219A1" & clinic_id == "SHP"),
    !(child_id == "29ADD61650890E19641D1393B35EE6E9E2AC0DFDEEC761F8F9A9BD49421DAEEA" & clinic_id == "SHP"),
    !(child_id == "2CFD9CB12F55A8ACDE4CA1F9D8D2939AE6F939B3E72C6304EF2F933EE2B37274" & clinic_id == "SHP"),
    !(child_id == "370EDC975643FA87DF526BCAB10082A071C191EFD8F8F3FCB38ACC1A98E2C709" & clinic_id == "SHP"),
    !(child_id == "375E731A25439DD4F887FB29EBFA24470DC6B60133F852FA54E2FE258BAE5721" & clinic_id == "MML"),
    !(child_id == "414C35276914437369C84B94BF042A55D7DD7C46B7512646800FFABE43D5FA3C" & clinic_id == "PDS"),
    !(child_id == "4711075FB2EDF21D86E9306D4B1C98222F2830CBBBA5F41069B93E3F3D11DCC4" & clinic_id == "PDS"),
    !(child_id == "4F024090318FEC3A0568E1B7F64B82F45BDA4FF8A644DA226D19EAA3A0CDCEF4" & clinic_id == "PDS"),
    !(child_id == "5CA24854AEBAD354FF21505564EA01F3E5C8810985DCFF9F950D6D184CB734A5" & clinic_id == "PDS"),
    !(child_id == "606C0615336FC171C9A86746AA47C1A662FA87383F7162D18C19483D11709542" & clinic_id == "SHP"),
    !(
      child_id == "6272F1566748D0C45E1CC0E564E6F755602CE2E9DC4EE2BD4634EA3EB23428A6" &
        parent_id == "EDF6BABE60936B9F8F2A92F51282C968A757F4570C57389F3B2EB3125A3C8518" &
        is.na(current_eligible_vaccination)
    ),
    !(child_id == "706A3E71B0146B51F800C4A8A6D7FE79DE3436CD25A5156C63F981DDF9987FB1" & clinic_id == "PDS"),
    !(child_id == "7ACB95BF9850B4C68474F2702FF8DB50BDA93C2984D67322D1E1201071F03D88" & clinic_id == "PDS"),
    !(child_id == "8BE5246F143E8B53EB866963494C2F383E51762B2F68CEE7AC58A211812844C8" & clinic_id == "SHP"),
    !(child_id == "A20264FA3807EA40BDB7939C272E779EDB9644D979DB638C5D9E6F25428C24F1" & clinic_id == "PDS"),
    !(child_id == "AE7FA6CA6D2444048B0DF1EF7DFCD59D66459A735110E4964475F4A6CD11C66C" & clinic_id == "SHP"),
    !(child_id == "BF5461CC2762AACDB1C0C8135A7FFBF4DAEE13ACE21E260FF0E5A74C7863D09B" & clinic_id == "SHP"),
    !(child_id == "DF7C97D6DA89752B8AF6368B41CC99938E3B89310F728C494B5650E25EBDC461" & clinic_id == "PDS"),
    !(child_id == "E763E694AF5D606EDBF93FAC5ED54CDFEDCF8C5C2BA2D675EB6A9AA87ABCD5D8" & clinic_id == "SHP"),
    !(child_id == "EC9350501310FB1B3843ACA1BBAE6B23BB8C8FFEF1C2B73C3EDE7B25C880748C" & clinic_id == "SHP"),
    !(child_id == "F2E18DDA25603B3F5774D84021D9D91B426ACAE0E7B02BDC06DD98EC91B6328C" & clinic_id == "SHP"),
    !(child_id == "69DE6A27C7411D884002A0277196B4B22491800E81FD38570EE0CB5DB1F1620C" & clinic_id == "PDS"),
    !(
      child_id == "45921E33AD72081F69D2A76CE02542FE22FEB8582DEBF062A402332C74D9631E" &
        parent_id == "B6C3178E7934D190FBBF2DAA1171599886E9AACA72057557382EC9F7A7E6D3C8" &
        is.na(current_eligible_vaccination)
    )
  )

# Other manual fixes ----

# The following parent ID's have 5 and 10 child ID's attached to them
# All of these child ID's are due for 2 month vaccinations within a 3-month span
# I'm assuming these are system ID issues
raw_data <- raw_data |>
  filter(parent_id != "96AEE34E1D8C4087C370A27702DFAB03CE4771CAE2D4C21517D58E1CA7866F0C") |>
  filter(parent_id != "0F32E5A69131A970B6BF86E5C2BC41B4ACE0FBECA8CF21578021100488E76168")

# In some cases, a parent has distinct child ID's but upon investigation it seems likely
# that it is actually the one child. Often, only one of the child ID's have multiple records.
# This is messy territory, but I've made a decision to exclude some of these after manual checks.
# This is pretty arbitrary however.
# It's possible that in some cases it is twins with only one having recorded vaccinations, but seems
# more likely that these are system issues with the child identifiers.
# It's also possible that in some cases I've assumed these are twins (and haven't excluded them here)
# when they are in fact also system identifier issues.
# e.g. see
# dat_all |>
#   filter(vax_first_parent) |>
#   count(parent_id) |>
#   filter(n > 1)
raw_data <- raw_data |>
  filter(
    !(parent_id == "1AA5073298F435F7A41D16FE717980DD4870E751CF2152136032EE1C25DD99C0" &
      child_id == "6F7AF60FA2555D4EB850D8DA71C0724191498342FF8EA425F530FE208A8C082D"),
    !(parent_id == "1E23D9F9E86A7F12CA41F7EA6F156FD4B6E664E4E7BC98A49AEBB7A129B8B130" &
      child_id == "C25AAFD3C998C08BCBF8797FFAE5B57E9E81F071604271E8A58C9FEAF0452973"),
    !(parent_id == "1EA6D88DEDCB7FB3D4009C17CC7A28CB1933B0425EEC29B90EE7B143D95F31FA" &
      child_id == "1F8CAEE150BE72381B8AB367314BEFCB6B06E03AA3E182EA6CCE1776ACB3E63C"),
    !(parent_id == "2D85022A3F38CFDB0CBC58B06C9DBD5D35D502060D1130A41E0C5614C949823F" &
      child_id == "E5F01F9546A823FE20B5C9173CF4381B54F5A14ECC2D0B8D9BD928DDBCC2BF5E"),
    !(parent_id == "2EE857316E7BB4399B410A6A21F812AFFF76C4C2D0A8489F9020EFB9A2B438B9" &
      child_id == "C21ECDDAFE9CA7A50E01B3A07CF80B202DE357913D7AD08DF13CEA4DB4AD0E56"),
    !(parent_id == "4012A30FCD7D24CA3C1AFB28A6AB998FE7121BFE0E375333433A396578E3BC92" &
      child_id == "0C94EF83266861F9F8B3E19A83111B20165F9BEB128DC678035953AC00D8CBD2"),
    !(parent_id == "5ADCD6AEF29A0EAC87FBC97694D350F6B613BB7EA3135540BFDFDB4DB0914002" &
      child_id == "F97FF4BBCEC719A8C82A27E3860B77C1FF9FDC0CEB19F2A18F742073EAB6DBDA"),
    !(parent_id == "6671694686EBD75D40A81580A374AF77A964AECB343B8752077004F38C71A3BD" &
      child_id == "D506EE72A763C4143F0BE5FC2B05321BD2EAE06B7BCB89EB7A919CEF76A854C6"),
    !(parent_id == "6DE907B343DAB7F09BB8231B51508B0FDE61517FE6DD6CB91C528A8029351152" &
      child_id == "32163B56C01B60FA1382D0359E291643FD1E4E4355F6B23FC800BAB000E95C83"),
    !(parent_id == "6EA889459D83A966A718E6CE467AAAFB7E390BC4907853279ED36FE26C92F8FC" &
      child_id == "7037B8C839C098126BE7384E62546C5177772B147B8D6F1DA0CF13428A1C68E5"),
    !(parent_id == "84546EC192090EA65801FF2AAD62D8A78DE3C12692A3A4703CF9FDB433B686FB" &
      child_id == "7D08108AC412886F36AE666D381AF88505D96E6787B070E9F0F0EC04870EF531"),
    !(parent_id == "849DCAF302214FD3B580874FA75F8A9BCFD20211BFE230C756C42E5B511EF07C" &
      child_id == "7EA69A8090DE376A70CAD92F2879128447B773D8C2DBAD849ABE5008FB2EE860"),
    !(parent_id == "952B39F3B665CABDBF34DF39BB50DC543F68E61DE31016E09B7A107A25FFAED3" &
      child_id == "2C3C9F3397E1A58F443F6F33C081C12A81CF702535C6E83726667A5DE7AA1664"),
    !(parent_id == "971DAB4233CB379C0E1ACF5B3B2EE0E35F2DC0DF7D0F1ABC13E8478B09FB0D35" &
      child_id == "C9C6FAB69F01C801D85646BED417BD2F8952F9B2C3E7BB158FC655E73883173E"),
    !(parent_id == "9B3D4EB2025CE6C2C7F6FBA821D3D98789E61289081DF0B8DB74E03DBE5F755E" &
      child_id == "5CEE0487124C93AD614705D423581271F0E4870F84927C4A1420EEE328C5BC6F"),
    !(parent_id == "A2A27C9A0E547AF84CD6E3E4F39508438B49BFDA7F540023B43DF8CE9D521F2E" &
      child_id == "954B74E86D8D40D50DBC18EEBF2BEEEB5BE690FE975C59531351707DF4F36549"),
    !(parent_id == "AA057DAC09C08C87BC08D1B4CEF55C7FE0C423E563D5B9EF47582B10F3DCBE15" &
      child_id == "7BF82FA0B794AF397DF252CDBABFB76628F1495A2C726ABE157DF21854CA56FB"),
    !(parent_id == "C042463549F07DE045D60F6C6FE9960E85FB7B41A7FDB19CC016D1274EDFCCF0" &
      child_id %in% c(
        "60B339851621265EC0FD8C0ECA24F22F5E51914D2BF19074C77036147C962DE3",
        "986C1BF8919B51592CF641559DBC05D97E14D9621CCB79B7A2759CEF7E0437E4",
        "9E9C7633A861F47E9C20A06219CFBC047BC80ACF76E6E9FB8BFF89CCDFCD2864"
      )),
    !(parent_id == "C3B77AD47D1D98F480EE01AAC555D58D25110992D236D3194548F49B5E0424A9" &
      child_id == "89F072F8687F5D0B5382D73890C50958A017AB7125C26FE30559694DFD2A2AD1"),
    !(parent_id == "CEA92626C3C74B746EF71FBD8950BCF28A752BEC90A724070DF3EAA23BC83D65" &
      child_id == "48BA7D50150AE54A0E5F0980738AA7D9413CF64EC638AE10CD2656E97775E0D3"),
    !(parent_id == "CEEC993526DD70809D4BDCBF53E958C3F74687124212B6F649A191B36EEF6D0E" &
      child_id == "0F2E2D6930F700B2A351C7B396CF2D246159104EBE1CEDAF670A929161371CD6"),
    !(parent_id == "D5EDD30FA1C51145E0401DD8A1CFFA813B71EA9216B2F894016860601601811B" &
      child_id == "5D669CE869E627A10EFB382F63BF9B839FA4BA60C321CFC7D90CCC332B396D61"),
    !(parent_id == "DC7FB3C845100B4A78348859222D5127A353AB9AF5E21A2C231B95EE4A76AD29" &
      child_id == "FBE6F5BC34D07075AF29A520A5DA8314914AF9066DE4DE2B4EC366ECF07F5843"),
    !(parent_id == "EC7F06896EFD0E95CB7438C79B72BCD9207FA0AF62116786924C734D6C6B9E8E" &
      child_id == "EC62ED2BFCEF61A2602FB22447604AC20A50BAD2195A11DD7B55090681C75181")
  )

# Additional fixes where it looks like we have "twins" despite them being excluded
# These seem to often (but not always) occur due to mismatched postcodes
# for the child/parent combination
# problem_ids <- dat |>
#   filter(!is.na(age)) |>
#   filter(n() > 1, .by = c(parent_id, age)) |>
#   arrange(parent_id, age) |>
#   filter(date_vaccine_due == lead(date_vaccine_due), .by = parent_id) |>
#   pull(parent_id)
raw_data <- raw_data |>
  filter(
    !(parent_id == "F9CDBB207D436295F3B55C57C3168B5C710F06A1016FC4E8136A8BAD27E4AD6F" &
      child_id == "86ACC206024CC1B6843B2FEFB7C565626958832DB709912B32C3F3B3C1761758"),
    !(parent_id == "F965F2E4AFB38AECE9B57E16E497F4FE87F0A0D34EDFCE1AF488765195278868" &
      child_id == "4836F1F66CDC6A1D5A51BE3D08F0D494E1132CD3FC4F904F5854DB7CBD15470B"),
    !(parent_id == "F34C5709C3DEAC7BA77F9C4E03354CF64268559CAA982E9A139747D15531FA66" &
      child_id == "527AB495E071F1CDD8CAFA1F5A6F7A422B1E325DD42EACFE4A8AFE2FE709590F"),
    !(parent_id == "EE237234E4D711E091E1C924902558D0A4CDA67B7F4702ADBC7B619CAC589BA8" &
      child_id == "E5E224211B04937B9D982CE850467C45F1D562D7432BA7CA86A08EDE0D613D0F"),
    !(parent_id == "D46B6C77F30573BA27D82C2A96F095820266429D65BD0522C8BEA8E9117AADE2" &
      child_id == "9091AD26142A2B6F8DBF9D91C48C5A404737FF59929299E27FA0CE1A0EBB952F"),
    !(parent_id == "CE147A83356C87A402EF637B4626DA41837007A6763A117BC51640817A8EAB42" &
      child_id == "D083FD61949C33D4AE25F0C94FBA3EDABAA3A402867F702EFEE4F231B8B27B38"),
    !(parent_id == "C962BFC33D9A127ED5FD1BFF060408E24108561DBB236CE067049F7D596ECF69" &
      child_id == "B33EB33B294ADC459E63A9319A7E2EAEEC52560F4C07BE0B2914C28A7E675323"),
    !(parent_id == "BDAD48C2C13A5C0D8F4AC9594B6660ECB8353FCF610173848F1BD10268F5CD94" &
      child_id == "5E0CC1D0E198DDAC85B36FB636FE7C2C4FB7ADB254FCFD097679750A555E0DB5"),
    !(parent_id == "95C0B9EDB3DD8E28614F926EDCC3715C6C3AFE83908D9AE3B4A132A595639656" &
      child_id == "8DD70548DADA034A5085DD3C54F929976E94AA211192FC59951288A007FAF808"),
    !(parent_id == "89E48BC78D96D7A4535DBE335A7C17D7CF84B97387003DB872D43F771B77D4AA" &
      child_id == "48FF887CB997C83F4E4F722A8B914088FA00367E17E279D1D55D3FB418E41FE8"),
    !(parent_id == "8117742FBEEE49827D2CE1599E2820B9781D3A8F005E25007EB2CC33C75F8357" &
      child_id == "E1C37BF9ED1F9B8222C7720FAC72EDE43F65A9D6BFF396C55B20293123A4CF59"),
    !(parent_id == "7DCC3686C30EE099B49872EA08996DA96C03626474FE5B620D6EF40FE25DE5B7" &
      child_id == "1B25FD9B0BB2528967EADB18E803C26AD2E8DC1C17DC9A273A8D6904BBF6E10F"),
    !(parent_id == "7DCC3686C30EE099B49872EA08996DA96C03626474FE5B620D6EF40FE25DE5B7" &
      child_id == "1B25FD9B0BB2528967EADB18E803C26AD2E8DC1C17DC9A273A8D6904BBF6E10F"),
    !(parent_id == "779C0B5E79664FB0031EFF1B86619FCB18C74E54A323EE01EEB404733D4511B9" &
      child_id == "83BAAFEB59CB971D60675396AC941E7C8248B88A635C70FBE8A7B73D02CE6758"),
    !(parent_id == "68C7D8280EEA6F7EBBFBA8F1C714A405BCF516CE3E25D7C92CEF6F8BECA292B9" &
      child_id == "4396022DE068EE1D2466F905EDF177C54AF74B64B2F8291D814E8ED14656CEE1"),
    !(parent_id == "60A4F81E8B6A5437FD721063ABACAD90339AA8062EFD0C1281E60B55EFC0AD4B" &
      child_id == "B3E9ACE16A831BD189C86DAF7556E14DCBCEEF81A7161247100232E0D0087A93"),
    !(parent_id == "55B72E1377268CB0FF98CC7AFB6A2BF779D21623AC8F9E9ECB10A51CCA1674B3" &
      child_id == "263379575075524000690DE04941256BA3534DB4942EE9BC74C46B5E2855DB09"),
    !(parent_id == "41ACAB1153D356CCBDDD6BB08C302F78E9BD75B31906C1C133A99411FC8350F8" &
      child_id == "80582D98BCEBF552A2D8614A7568E4A809EA9DF0454C9ED3FCBDACCAA1CECB51"),
    !(parent_id == "332406B9ABE81D17F3994EE22DEBC64203ED830166ACA8896FD01A9ADEEDFB7C" &
      child_id == "FEECE7C921A21E5F5D56381C660065446E6D050BF86436BAEF234356E7E270CC"),
    !(parent_id == "32BDFEB768365405596BB598667991AA2BBAB2EBB5ED6D43C50D071C22B5C93F" &
      child_id == "905ACBF0AB25A3BB7E77BEDCFABE384345F5A60809DACE0FE6E62C9504FF4A57"),
    !(parent_id == "26872C04B78CDDCE5C21C6AA7831453B38D00CBAD4C3A053A2C7A27216B0DF3D" &
      child_id == "8D038993AFB3E7B3325F0AEE7F9B910966171FEC1B1EB0E9F8BBF33FD61C1C37"),
    !(parent_id == "21D6ACD24271DED7A33564C5A186B311A147C498A67A0B832485ECE355E07C60" &
      child_id == "D18E0D409DA722D128DF3C0CB78E20F77A47493F64C0D7D883778C2DE2546502"),
    !(parent_id == "18F25CB9ABB3977165DDB12C1B6B3694C5B3441D33A6C93B1F20B3FC26C81636" &
      child_id == "102E5D7B16DEC5A5B5D7CAD9437274EAF52A0F7524C7928534A8617F4F46FD69"),
    !(parent_id == "08BF2EEA36D8B2C787DFE0A1CF4C8010A7992F8FA53C194B5CD3BEB6A74F366C" &
      child_id == "AE5F68CCCD2438E1185E45F40925323649391F43410C3A1344609CAB863DE6DC"),
    !(parent_id == "04BB5783E499829E90CB69FB62EF0BEAEAB03236C427C38A9E01587939741134" &
      child_id == "29FCEDC04CF44564DE5848A93734AD279B7E5149CA68AD8EB55E6A9F188453DF"),
    !(parent_id == "036F75548FCA8956D41667FC13A3C70D0BEDA8C73CEEF51A4A3D29F47B3158A2" &
      child_id == "722986D146EEDE6C5E9AE4A773F44840E0FBA264BC369C0D8D0679F8BBA9AA7B"),
    !(parent_id == "1F85C4083308E9565DD67316C11B3EDB0AA1AB984EF7C56BD5AA126C05F6A540" &
      child_id == "A11D29A3AA60648E2B8459D460D55FF0B2219FCC126CB9D5D230DB8F781897AF"),
    !(parent_id == "FBEAB4FE9FA86C45070EA29CFBE3009F20947525254365FEA3F0E08B92A9970B" &
      child_id == "23971E3BDDEA6C4541AF59CEDD84AAD291ED3B72907340D33909A6CACA9E4FF2"),
    !(parent_id == "5EB940B38F0334BDA9C106D872608C27D09228C1228A2A0D23814B9B330D05F2" &
      child_id == "5EE5EB226C37A0093E536795DC1CC72DB123596FC71E46ADE69F34F560799F34"),
    !(parent_id == "4D54C775420254B9F4A4DF8CB28D395814F53F0D973B4F6B9017A218F467371C" &
      child_id == "FE91417C95CC036024729974D312654DB78976327F9AA86D743E7EE0B5619779"),
    !(parent_id == "4BE8A1A4CA4078260CEBF1E4064C2736043FDBC42D7D61170A815E1D2359B822" &
      child_id == "F5DB68079B69BC8D91CB39BD69EA6C7764FA514F4EA5E5027FC619A9781FDD2C"),
    !(parent_id == "0DE93675259B8F1C33364DDC75236DAD3BCE382725714CC7F2206629725018BA" &
      child_id == "F2D6ABB7CA05FBB3847C03858EB5CB8E4A30E61DE446B82FB7EA5A9414B6F1AF"),
    !(parent_id == "0A338EBD29ED0B00E4F8FFFE96E14DAD9EC9C224479AC23A0C0A11A58AD1E111" &
      child_id == "A61CC994FD467BDAFD0BB0820240F3725C7C62A59012DE4EF51C038D3681214D"),
    !(parent_id == "04F442A5509830554D1253E93856DA35AF3CF2DE437010A5B1B4ED140CCC5CE7" &
      child_id == "3986BB9FCB262F0984BBB0141C294D73ECB70809CE2F94CEEEF2AAC5017D9D4D")
  )
# A slightly more involved correction
raw_data <- raw_data |>
  mutate(
    child_id = if_else(
      parent_id == "446F1B7A33345EC5932306CE6644C5676658999BDA34FD791F298F45073E3DC7" &
        child_id == "CAEA9A0B5C31CD7CD443A0CCB9F7A78A7AF26940A940400315DC6B47F8907315" &
        current_eligible_vaccination == "4",
      "66763680D1286B428B82328A5DAFEF77647606992B8B8A25DE7EDCF012CBACD7",
      child_id
    )
  ) |>
  filter(
    !(parent_id == "446F1B7A33345EC5932306CE6644C5676658999BDA34FD791F298F45073E3DC7" &
      child_id == "CAEA9A0B5C31CD7CD443A0CCB9F7A78A7AF26940A940400315DC6B47F8907315")
  )
# Another where child ID seems to have switched for one record only
raw_data <- raw_data |>
  mutate(
    child_id = if_else(
      parent_id == "45505E870C8753A3B700AC8AA8D03EB9739A7A44AF0000BC63603D4412C77C1F" &
        child_id == "1A70E005BE8444B743035BE4FB22BF399C15C3086466CCB1356C04240111A5AA" &
        current_eligible_vaccination == "12",
      "5207485C2162899DCDDF711C07AEF40FE525B54E81424DE3B1DA6E9E42C39E46",
      child_id
    )
  ) |>
  filter(
    !(parent_id == "45505E870C8753A3B700AC8AA8D03EB9739A7A44AF0000BC63603D4412C77C1F" &
      child_id == "1A70E005BE8444B743035BE4FB22BF399C15C3086466CCB1356C04240111A5AA")
  )


# Transform data ----
dat <- raw_data |>
  # Filter out the datavation test clinic which accidentally synced.
  filter(clinic_id != "DVN") |>
  # Filter out any parents who opted out of SMS
  filter(!any(opted_out == 1, na.rm = TRUE), .by = parent_id) |>
  select(!ends_with(c("_clean", "_comment"))) |>
  select(!child_date_of_birth) |>
  mutate(current_eligible_vaccination = as.numeric(current_eligible_vaccination)) |>
  arrange(child_id, current_eligible_vaccination) |>
  rename(rand = randomisation_outcome, age = current_eligible_vaccination) |>
  # Need to realign SMS and vaccine receipt dates
  mutate(
    ctrl = as.numeric(rand == 1),
    date_vax_due = date(date_vaccine_due),
    date_vax_rec = date(case_when(
      # If there's no change, it must be missing
      date_of_vaccination_administration == lead(date_of_vaccination_administration) ~ NA_Date_,
      # Otherwise should be in subsequent row
      TRUE ~ lead(date_of_vaccination_administration),
    )),
    vax_name_rec = case_when(
      date_of_vaccination_administration == lead(date_of_vaccination_administration) ~ NA_character_,
      TRUE ~ lead(product_name_of_vaccine_administered)
    ),
    date_sms_due = date(expected_date_sms_sent),
    date_sms_snd = case_when(
      # If Sunday gets sent Monday, if Saturday gets sent Friday
      is.na(date_sms_due) ~ NA_Date_,
      wday(date_sms_due) == 1 ~ date_sms_due + 1,
      wday(date_sms_due) == 7 ~ date_sms_due - 1,
      TRUE ~ date_sms_due
    ),
    date_sms_rec = date(case_when(
      # Sometimes actual row lines up with expected row
      abs(expected_date_sms_sent - actual_date_sms_sent) <= 1 ~ actual_date_sms_sent,
      # If there's no change, it must be missing
      lead(actual_date_sms_sent) <= actual_date_sms_sent ~ NA_Date_,
      # Per the intervention, 7-days is the maximum lag,
      # just allow 14 in case anything unexpected going on
      lead(actual_date_sms_sent) - expected_date_sms_sent > 14 ~ NA_Date_,
      # Most often it's just in the subsequent row
      TRUE ~ lead(actual_date_sms_sent)
    )),
    .by = c(child_id)
  )

# In some cases, the vaccination receipt is actually in the right place for 2 month occasions
# In these cases, I fill in the missing vaccine receipt so long as it is within 28 days
# See:
# dat |>
#   filter(
#     age == 2,
#     !is.na(date_of_vaccination_administration)
#   ) |>
#   select(child_id, age, date_vaccine_due, date_of_vaccination_administration, date_vax_due, date_vax_rec)

dat <- dat |>
  mutate(
    date_vax_rec = if_else(
      age == 2 &
        !is.na(date_of_vaccination_administration) &
        is.na(date_vax_rec) &
        between(date_of_vaccination_administration, date_vaccine_due - 28, date_vaccine_due + 28),
      date_of_vaccination_administration,
      date_vax_rec
    ),
    vax_name_rec = if_else(
      age == 2 &
        !is.na(date_of_vaccination_administration) &
        is.na(date_vax_rec) &
        between(date_of_vaccination_administration, date_vaccine_due - 28, date_vaccine_due + 28),
      product_name_of_vaccine_administered,
      vax_name_rec
    )
  )

dat <- dat |>
  mutate(
    tt_vax = interval(date_vax_due, date_vax_rec) %/% days(1),
    tt_sms = interval(date_sms_due, date_sms_rec) %/% days(1),
    tt_sms_vax = interval(date_vax_due, date_sms_rec) %/% days(1),
    tt_sms_snd_vax = interval(date_vax_due, date_sms_snd) %/% days(1),
  ) |>
  mutate(
    # Positive censoring, if vax is too late, it could be for the subsequent vaccine, some conservative limits
    # given system drop out occurs anywhere from 28 to 31 days before next vax is due
    tt_cens_pos = case_when(
      age %in% c(2, 4) ~ 31,
      age %in% c(6, 12) ~ 140,
      age %in% c(18, 48) ~ 140,
    )
  ) |>
  mutate(
    # Negative censoring, unlikely to receive a vaccine more than 1 month before it's due...
    # Usually negatives are due to a previous vax, e.g. 48-month receipt date is actually for 18-month vaccine
    tt_cens_neg = -28,
    # Apply censoring to time-to-vax
    tt_vax_cens = if_else(between(tt_vax, tt_cens_neg, 28), tt_vax, NA_real_),
    tt_vax_cens_ext = if_else(between(tt_vax, tt_cens_neg, tt_cens_pos), tt_vax, NA_real_),
    # Any vax received?
    vax_rec = if_else(!is.na(tt_vax_cens), 1, 0),
    # Vax received on time?
    # I currently count them as "on time" if they are 28 days either side of the due date
    # This is to align with the system, where if a vax is received at say -21, they drop out and do not get an SMS
    # This is somewhat arbitrary. Could be, say, (-14, 28), or (-21, 28) etc.
    vax_rec_ot = case_when(
      is.na(tt_vax_cens) ~ 0,
      between(tt_vax_cens, -28, 28) ~ 1,
      TRUE ~ 0
    )
  ) |>
  arrange(child_id, date_vax_due) |>
  # Filter out vaccinations due before trial actually started
  filter(between(date_vax_due, as.Date("2021-02-04"), as.Date("2024-03-25")) | is.na(date_vaccine_due))

qs::qsave(dat, file = file.path(Sys.getenv("AUTOMATIC_RDS"), "data-transformed.qs"))
